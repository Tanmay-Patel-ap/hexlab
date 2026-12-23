"""Gasketed plate-and-frame exchanger (Kakac & Liu Ch. 10)."""

from __future__ import annotations

import json
import math
from pathlib import Path

from common import Result, Stream, balance, best_of, lmtd, simple_tac
from properties import props_at

TABLES_FILE = Path(__file__).resolve().parents[1] / "data" / "plate_tables.json"
MAX_ITER = 50
REL_TOL = 1e-4


def load_tables() -> dict:
    return json.loads(TABLES_FILE.read_text(encoding="utf-8"))


def is_applicable(hot: Stream, cold: Stream) -> bool:
    return (
        max(hot.pressure, cold.pressure) <= 2.5e6
        and max(hot.t_in, cold.t_in) <= 150.0
        and not (hot.particulates or cold.particulates)
    )


def evaluate(
    hot: Stream,
    cold: Stream,
    n_plates: int,
    plate: dict | None = None,
    n_passes: int = 1,
    tables: dict | None = None,
) -> Result:
    tables = tables or load_tables()
    plate = plate or tables["plates"][0]
    chev = tables["chevron"][str(plate["chevron_deg"])]
    mu_exp = float(chev.get("mu_exp", 0.17))

    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)
    th_m = 0.5 * (hot.t_in + th_out)
    tc_m = 0.5 * (cold.t_in + tc_out)
    fh = props_at(hot, th_m)
    fc = props_at(cold, tc_m)

    gap = float(plate["gap_m"])
    phi = float(plate["phi"])
    width = float(plate["w_m"])
    length = float(plate["l_m"])
    port_d = float(plate["port_d_m"])
    thick = float(plate["thickness_m"])
    k_wall = float(plate["k_wall"])
    plate_area = float(plate["area_m2"])

    de = 2.0 * gap / phi
    a_ch = gap * width
    n_ch_pass = max((n_plates - 1) / (2.0 * n_passes), 1.0)

    v_h = m_h / (fh.rho * n_ch_pass * a_ch)
    v_c = m_c / (fc.rho * n_ch_pass * a_ch)
    re_h = fh.rho * v_h * de / fh.mu
    re_c = fc.rho * v_c * de / fc.mu
    pr_h = fh.cp * fh.mu / fh.k
    pr_c = fc.cp * fc.mu / fc.k

    # Iterate wall temperature Tw and viscosity ratio (mu/mu_w)^0.17 (Kakac & Liu Eq. 10.16)
    tw = 0.5 * (th_m + tc_m)
    r_wall = thick / k_wall
    u_prev = u = h_h = h_c = 0.0
    mu_r_h = mu_r_c = 1.0
    for _ in range(MAX_ITER):
        mu_r_h = fh.mu / props_at(hot, tw).mu
        mu_r_c = fc.mu / props_at(cold, tw).mu
        h_h = float(chev["C_h"]) * max(re_h, 1.0) ** float(chev["n"]) * pr_h ** (1 / 3) * (mu_r_h**mu_exp) * fh.k / de
        h_c = float(chev["C_h"]) * max(re_c, 1.0) ** float(chev["n"]) * pr_c ** (1 / 3) * (mu_r_c**mu_exp) * fc.k / de
        u = 1.0 / (1 / h_h + r_wall + 1 / h_c + hot.fouling + cold.fouling)
        tw = (h_h * th_m + h_c * tc_m) / (h_h + h_c)
        if u_prev and abs(u - u_prev) / u_prev < REL_TOL:
            break
        u_prev = u

    a_prov = max(n_plates - 2, 1) * plate_area
    a_req = q / (u * dt_lm)
    od = (a_prov - a_req) / a_req

    # Channel dP (Eq. 10.20) + port dP = 1.4 * Np * Gp^2 / (2*rho) (Eq. 10.22)
    a_port = math.pi * port_d**2 / 4.0
    f_h = float(chev["K_p"]) / max(re_h, 1.0) ** float(chev["m"])
    f_c = float(chev["K_p"]) / max(re_c, 1.0) ** float(chev["m"])
    dp_h = (
        4.0 * f_h * (length * n_passes / de) * (0.5 * fh.rho * v_h**2) * (mu_r_h**-mu_exp)
        + 1.4 * n_passes * (0.5 * fh.rho * (m_h / (fh.rho * a_port)) ** 2)
    )
    dp_c = (
        4.0 * f_c * (length * n_passes / de) * (0.5 * fc.rho * v_c**2) * (mu_r_c**-mu_exp)
        + 1.4 * n_passes * (0.5 * fc.rho * (m_c / (fc.rho * a_port)) ** 2)
    )
    tac = simple_tac(a_prov, m_h / fh.rho, dp_h, m_c / fc.rho, dp_c, cost_per_m2=650.0)

    reason = ""
    if not (0.1 <= v_h <= 2.5 and 0.1 <= v_c <= 2.5):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    return Result("plate", f"{plate['model']} {plate['chevron_deg']}deg N={n_plates}", a_prov, u, dp_h, dp_c, tac, not reason, reason)


def design(hot: Stream, cold: Stream) -> Result | None:
    if not is_applicable(hot, cold):
        return None
    tables = load_tables()
    candidates = [
        evaluate(hot, cold, n_p, plate=plate, tables=tables)
        for plate in tables["plates"]
        for n_p in (9, 11, 13, 15, 21, 31, 41, 51, 71, 105)
    ]
    return best_of(candidates)
