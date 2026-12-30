from __future__ import annotations

import json
import math
from functools import lru_cache
from pathlib import Path

from common import Duty, Result, Stream, best_of, cost_warnings, estimate_tac, prepare_duty
from properties import props_at

TABLES_FILE = Path(__file__).resolve().parents[1] / "data" / "plate_tables.json"
MAX_ITER = 50
REL_TOL = 1e-4
MAX_PRESSURE_PA = 2.5e6
MAX_TEMP_C = 150.0
DESIGN_PLATE_COUNTS = (9, 11, 13, 15, 21, 31, 41, 51, 71, 105)


@lru_cache(maxsize=1)
def load_tables() -> dict:
    return json.loads(TABLES_FILE.read_text(encoding="utf-8"))


def applicability_reasons(hot: Stream, cold: Stream) -> tuple[bool, list[str]]:
    max_p = max(hot.pressure, cold.pressure)
    max_t = max(hot.t_in, cold.t_in)
    reasons: list[str] = []
    ok = True
    if max_p > MAX_PRESSURE_PA:
        ok = False
        reasons.append(f"Pressure {max_p/1e5:.1f} bar > 25 bar gasket limit.")
    if max_t > MAX_TEMP_C:
        ok = False
        reasons.append(f"Temperature {max_t:.1f} C > 150 C gasket limit.")
    if hot.particulates or cold.particulates:
        ok = False
        reasons.append("Particulates block narrow plate channels.")
    if hot.dirty or cold.dirty:
        reasons.append("Warning: dirty/fouling service increases plate maintenance.")
    if ok and not reasons:
        reasons.append("Compact, high-U option suited to clean liquids and close approaches.")
    return ok, reasons


def is_applicable(hot: Stream, cold: Stream) -> bool:
    return applicability_reasons(hot, cold)[0]


def _evaluate_core(hot: Stream, cold: Stream, n_plates: int, plate: dict, n_passes: int, tables: dict, duty: Duty) -> Result:
    if n_plates < 3 or n_passes < 1:
        raise ValueError("Plate exchanger requires n_plates >= 3 and n_passes >= 1.")
    chev = tables["chevron"][str(plate["chevron_deg"])]
    mu_exp = float(chev.get("mu_exp", 0.17))

    gap, phi = float(plate["gap_m"]), float(plate["phi"])
    width, length = float(plate["w_m"]), float(plate["l_m"])
    port_d = float(plate["port_d_m"])
    r_wall = float(plate["thickness_m"]) / float(plate["k_wall"])
    plate_area = float(plate["area_m2"])

    de = 2.0 * gap / phi
    n_ch_pass = max((n_plates - 1) / (2.0 * n_passes), 1.0)
    v_h = duty.m_h / (duty.fh.rho * n_ch_pass * gap * width)
    v_c = duty.m_c / (duty.fc.rho * n_ch_pass * gap * width)
    re_h = duty.fh.rho * v_h * de / duty.fh.mu
    re_c = duty.fc.rho * v_c * de / duty.fc.mu
    pr_h = duty.fh.cp * duty.fh.mu / duty.fh.k
    pr_c = duty.fc.cp * duty.fc.mu / duty.fc.k

    tw = 0.5 * (duty.th_m + duty.tc_m)
    has_var_mu = bool(hot.coolprop_name or cold.coolprop_name)
    u_prev = u = 0.0
    mu_r_h = mu_r_c = 1.0
    converged = False
    for _ in range(MAX_ITER):
        mu_r_h = duty.fh.mu / props_at(hot, tw).mu
        mu_r_c = duty.fc.mu / props_at(cold, tw).mu
        h_h = float(chev["C_h"]) * max(re_h, 1.0) ** float(chev["n"]) * pr_h ** (1 / 3) * (mu_r_h**mu_exp) * duty.fh.k / de
        h_c = float(chev["C_h"]) * max(re_c, 1.0) ** float(chev["n"]) * pr_c ** (1 / 3) * (mu_r_c**mu_exp) * duty.fc.k / de
        u = 1.0 / (1 / h_h + r_wall + 1 / h_c + hot.fouling + cold.fouling)
        if not has_var_mu or (u_prev and abs(u - u_prev) / u_prev < REL_TOL):
            converged = True
            break
        tw = (h_h * duty.th_m + h_c * duty.tc_m) / (h_h + h_c)
        u_prev = u

    a_prov = max(n_plates - 2, 1) * plate_area
    a_req = duty.q / (u * duty.dt_lm)
    od = (a_prov - a_req) / a_req

    a_port = math.pi * port_d**2 / 4.0
    f_h = float(chev["K_p"]) / max(re_h, 1.0) ** float(chev["m"])
    f_c = float(chev["K_p"]) / max(re_c, 1.0) ** float(chev["m"])
    dp_h = (
        4.0 * f_h * (length * n_passes / de) * (0.5 * duty.fh.rho * v_h**2) * (mu_r_h**-mu_exp)
        + 1.4 * n_passes * (0.5 * duty.fh.rho * (duty.m_h / (duty.fh.rho * a_port)) ** 2)
    )
    dp_c = (
        4.0 * f_c * (length * n_passes / de) * (0.5 * duty.fc.rho * v_c**2) * (mu_r_c**-mu_exp)
        + 1.4 * n_passes * (0.5 * duty.fc.rho * (duty.m_c / (duty.fc.rho * a_port)) ** 2)
    )
    tac = estimate_tac("plate", a_prov, duty.m_h / duty.fh.rho, dp_h, duty.m_c / duty.fc.rho, dp_c)

    reason = ""
    if not (0.1 <= v_h <= 2.5 and 0.1 <= v_c <= 2.5):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    warns = cost_warnings("plate", a_prov)
    if not converged:
        warns += (f"Tw/U iteration did not reach {REL_TOL:.0e} within {MAX_ITER} iterations.",)
    if (n_plates - 1) % (2 * n_passes) != 0:
        warns += (f"Non-integer channels per pass ({(n_plates - 1) / (2.0 * n_passes):.2f}) for N={n_plates}, {n_passes}p.",)
    if n_passes > 1:
        warns += (f"Multi-pass plate F-factor assumed 1.0 for {n_passes}p (slightly optimistic).",)

    return Result("plate", f"{plate['model']} {plate['chevron_deg']}deg N={n_plates} {n_passes}p", a_prov, u, dp_h, dp_c, tac, not reason, reason, warns)


def evaluate(
    hot: Stream, cold: Stream, n_plates: int, plate: dict | None = None, n_passes: int = 1, tables: dict | None = None,
) -> Result:
    tables = tables or load_tables()
    return _evaluate_core(hot, cold, n_plates, plate or tables["plates"][0], n_passes, tables, prepare_duty(hot, cold))


def design(hot: Stream, cold: Stream) -> Result | None:
    if not is_applicable(hot, cold):
        return None
    tables = load_tables()
    duty = prepare_duty(hot, cold)
    return best_of([
        _evaluate_core(hot, cold, n_p, plate, n_pass, tables, duty)
        for plate in tables["plates"]
        for n_pass in (1, 2)
        for n_p in DESIGN_PLATE_COUNTS
        if (n_p - 1) % (2 * n_pass) == 0
    ])
