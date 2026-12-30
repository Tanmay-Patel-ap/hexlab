from __future__ import annotations

import json
import math
from functools import lru_cache
from pathlib import Path

from common import Duty, Result, Stream, allocate_fluids, best_of, cost_warnings, estimate_tac, f_factor, overall_u, prepare_duty
from properties import props_at

TABLES_FILE = Path(__file__).resolve().parents[1] / "data" / "shell_tube_tables.json"
MAX_ITER = 50
REL_TOL = 1e-4
MAX_SHELLS = 6
TUBE_OD, TUBE_ID = 0.020, 0.016
DESIGN_TUBES = ((0.016, 0.0128), (0.020, 0.016), (0.025, 0.021))
DESIGN_TUBE_COUNTS = (24, 48, 80, 120, 160, 240, 360, 500, 720, 1000)


@lru_cache(maxsize=1)
def load_tables() -> dict:
    return json.loads(TABLES_FILE.read_text(encoding="utf-8"))


@lru_cache(maxsize=1)
def _compiled_curves() -> dict:
    t = load_tables()
    return {
        "shell_jf": {int(c): tuple((float(r[0]), float(r[i + 1])) for r in t["shell_jf"]["rows"]) for i, c in enumerate(t["shell_jf"]["baffle_cuts"])},
        "shell_jh": {int(c): tuple((float(r[0]), float(r[i + 1])) for r in t["shell_jh"]["rows"]) for i, c in enumerate(t["shell_jh"]["baffle_cuts"])},
        "tube_jf": tuple((float(r[0]), float(r[1])) for r in t["tube_jf"]),
        "tube_jh_lds": tuple(float(v) for v in t["tube_jh"]["l_over_d"]),
        "tube_jh_rows": tuple((float(r[0]), tuple(float(v) for v in r[1:])) for r in t["tube_jh"]["rows"]),
    }


def _interp_linear(xs: list[float] | tuple[float, ...], ys: list[float] | tuple[float, ...], x: float) -> float:
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for i in range(len(xs) - 1):
        x1, x2 = xs[i], xs[i + 1]
        if x1 <= x <= x2:
            return ys[i] + (x - x1) * (ys[i + 1] - ys[i]) / (x2 - x1)
    return ys[-1]


def _interp_loglog(pts: list[tuple[float, float]] | tuple[tuple[float, float], ...], x: float) -> float:
    if x <= pts[0][0]:
        return pts[0][1]
    if x >= pts[-1][0]:
        return pts[-1][1]
    for i in range(len(pts) - 1):
        (x1, y1), (x2, y2) = pts[i], pts[i + 1]
        if x1 <= x <= x2:
            t = (math.log(x) - math.log(x1)) / (math.log(x2) - math.log(x1))
            return math.exp(math.log(y1) + t * (math.log(y2) - math.log(y1)))
    return pts[-1][1]


def _lookup_shell_factor(table: dict, re: float, baffle_cut: int = 25) -> float:
    if baffle_cut not in table["baffle_cuts"]:
        raise ValueError(f"Unsupported baffle_cut={baffle_cut}; valid cuts are {table['baffle_cuts']}.")
    idx = table["baffle_cuts"].index(baffle_cut) + 1
    return _interp_loglog([(float(row[0]), float(row[idx])) for row in table["rows"]], re)


def _lookup_tube_jh(table: dict, re: float, l_over_d: float) -> float:
    lds = tuple(float(v) for v in table["l_over_d"])
    rows = tuple((float(row[0]), tuple(float(v) for v in row[1:])) for row in table["rows"])
    return _lookup_tube_jh_compiled(lds, rows, re, l_over_d)


def _lookup_tube_jh_compiled(
    lds: tuple[float, ...], rows: tuple[tuple[float, tuple[float, ...]], ...], re: float, l_over_d: float,
) -> float:
    if re <= rows[0][0]:
        return _interp_linear(lds, rows[0][1], l_over_d)
    if re >= rows[-1][0]:
        return _interp_linear(lds, rows[-1][1], l_over_d)
    for i in range(len(rows) - 1):
        (x1, ys1), (x2, ys2) = rows[i], rows[i + 1]
        if x1 <= re <= x2:
            y1, y2 = _interp_linear(lds, ys1, l_over_d), _interp_linear(lds, ys2, l_over_d)
            t = (math.log(re) - math.log(x1)) / (math.log(x2) - math.log(x1))
            return math.exp(math.log(y1) + t * (math.log(y2) - math.log(y1)))
    return _interp_linear(lds, rows[-1][1], l_over_d)


def _clearance_m(tables: dict, db_m: float, head: str = "split_ring_floating_head") -> float:
    c = tables["clearance_mm"]
    if head not in c or head == "db_m":
        raise ValueError(f"Unsupported shell head type: '{head}'.")
    return _interp_linear(c["db_m"], c[head], db_m) / 1000.0


def _evaluate_core(
    hot: Stream, cold: Stream, n_tubes: int, length: float, baffle_ratio: float, baffle_cut: int,
    hot_in_tubes: bool, layout: str, tube_od: float, tube_id: float, k_wall: float, n_passes: int,
    n_shells: int, head: str, tables: dict, curves: dict | None, duty: Duty, f_val: float,
) -> Result:
    if n_tubes < 1 or n_passes < 1 or n_shells < 1 or length <= 0 or baffle_ratio <= 0:
        raise ValueError("n_tubes, n_passes, n_shells, length, and baffle_ratio must be positive.")
    if tube_id <= 0 or tube_od <= tube_id or k_wall <= 0:
        raise ValueError("Tube diameters must satisfy 0 < tube_id < tube_od and k_wall > 0.")
    key = f"{layout}_1.25_{n_passes}p"
    if key not in tables["bundle_constants"]:
        raise ValueError(f"Unsupported bundle configuration '{key}'.")
    if baffle_cut not in tables["shell_jh"]["baffle_cuts"]:
        raise ValueError(f"Unsupported baffle_cut={baffle_cut}; valid cuts are {tables['shell_jh']['baffle_cuts']}.")

    bc = tables["bundle_constants"][key]
    pitch = 1.25 * tube_od
    d_b = tube_od * (n_tubes / bc["K1"]) ** (1 / bc["n1"])
    d_s = d_b + _clearance_m(tables, d_b, head)
    l_b = baffle_ratio * d_s

    if hot_in_tubes:
        s_t, f_t, m_t, t_t_m = hot, duty.fh, duty.m_h, duty.th_m
        s_s, f_s, m_s, t_s_m = cold, duty.fc, duty.m_c, duty.tc_m
    else:
        s_t, f_t, m_t, t_t_m = cold, duty.fc, duty.m_c, duty.tc_m
        s_s, f_s, m_s, t_s_m = hot, duty.fh, duty.m_h, duty.th_m

    v_t = m_t / (f_t.rho * (n_tubes / n_passes) * math.pi * tube_id**2 / 4)
    re_t = f_t.rho * v_t * tube_id / f_t.mu
    pr_t = f_t.cp * f_t.mu / f_t.k

    de_s = ((1.27 / tube_od) * (pitch**2 - 0.785 * tube_od**2)) if layout == "square" else ((1.10 / tube_od) * (pitch**2 - 0.917 * tube_od**2))
    v_s = m_s / (f_s.rho * ((pitch - tube_od) / pitch) * d_s * l_b)
    re_s = f_s.rho * v_s * de_s / f_s.mu
    pr_s = f_s.cp * f_s.mu / f_s.k

    if curves is not None:
        jh_t = _lookup_tube_jh_compiled(curves["tube_jh_lds"], curves["tube_jh_rows"], re_t, length / tube_id)
        jf_t = _interp_loglog(curves["tube_jf"], re_t)
        jh_s = _interp_loglog(curves["shell_jh"][baffle_cut], re_s)
        jf_s = _interp_loglog(curves["shell_jf"][baffle_cut], re_s)
    else:
        jh_t = _lookup_tube_jh(tables["tube_jh"], re_t, length / tube_id)
        jf_t = _interp_loglog([(float(r[0]), float(r[1])) for r in tables["tube_jf"]], re_t)
        jh_s = _lookup_shell_factor(tables["shell_jh"], re_s, baffle_cut)
        jf_s = _lookup_shell_factor(tables["shell_jf"], re_s, baffle_cut)

    tw = 0.5 * (duty.th_m + duty.tc_m)
    has_var_mu = bool(s_t.coolprop_name or s_s.coolprop_name)
    u_prev = u = 0.0
    mu_r_t = mu_r_s = 1.0
    converged = False
    for _ in range(MAX_ITER):
        mu_r_t = f_t.mu / props_at(s_t, tw).mu
        mu_r_s = f_s.mu / props_at(s_s, tw).mu
        h_t = jh_t * re_t * pr_t ** (1 / 3) * (mu_r_t**0.14) * f_t.k / tube_id
        h_s = jh_s * re_s * pr_s ** (1 / 3) * (mu_r_s**0.14) * f_s.k / de_s
        u = overall_u(h_t, h_s, s_t.fouling, s_s.fouling, tube_id, tube_od, k_wall)
        if not has_var_mu or (u_prev and abs(u - u_prev) / u_prev < REL_TOL):
            converged = True
            break
        h_io = h_t * (tube_id / tube_od)
        tw = (h_io * t_t_m + h_s * t_s_m) / (h_io + h_s)
        u_prev = u

    a_req = duty.q / (u * f_val * duty.dt_lm) if f_val > 0 else math.inf
    a_prov = n_shells * n_tubes * math.pi * tube_od * length
    od = (a_prov - a_req) / a_req if math.isfinite(a_req) else -1.0

    m_exp = 0.25 if re_t <= 2100 else 0.14
    dp_t = n_shells * n_passes * (8 * jf_t * (length / tube_id) * (mu_r_t**-m_exp) + 2.5) * (0.5 * f_t.rho * v_t**2)
    dp_s = n_shells * 8 * jf_s * (d_s / de_s) * (length / l_b) * (0.5 * f_s.rho * v_s**2) * (mu_r_s**-0.14)
    dp_h, dp_c = (dp_t, dp_s) if hot_in_tubes else (dp_s, dp_t)

    cost_key = "u_tube" if head == "fixed_and_u_tube" else "floating_head"
    tac = estimate_tac(cost_key, a_prov, duty.m_h / duty.fh.rho, dp_h, duty.m_c / duty.fc.rho, dp_c, n_units=n_shells)

    reason = ""
    if f_val < 0.75:
        reason = "f_factor"
    elif not (0.5 <= v_t <= 4.0 and 0.3 <= v_s <= 1.5):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    warns = cost_warnings(cost_key, a_prov, n_units=n_shells)
    if not converged:
        warns += (f"Tw/U iteration did not reach {REL_TOL:.0e} within {MAX_ITER} iterations.",)
    if not (0.2 <= baffle_ratio <= 1.0):
        warns += (f"Baffle ratio lB/Ds={baffle_ratio:.2f} outside typical [0.20, 1.00] range.",)
    l_over_ds = length / d_s
    if not (5.0 <= l_over_ds <= 10.0):
        warns += (f"Shell aspect ratio L/Ds={l_over_ds:.1f} outside typical [5, 10] guideline.",)

    side = "H-in-T" if hot_in_tubes else "C-in-T"
    cfg = f"{n_shells}sh Nt={n_tubes} {int(tube_od*1000)}mm {layout[:3]} {n_passes}p L={length}m lB/Ds={baffle_ratio} ({side})"
    return Result("shell_tube", cfg, a_prov, u, dp_h, dp_c, tac, not reason, reason, warns)


def evaluate(
    hot: Stream, cold: Stream, n_tubes: int, length: float, baffle_ratio: float, baffle_cut: int = 25,
    hot_in_tubes: bool | None = None, layout: str = "triangular", tube_od: float = TUBE_OD, tube_id: float = TUBE_ID,
    k_wall: float = 45.0, n_passes: int = 2, n_shells: int = 1, head: str = "split_ring_floating_head",
    tables: dict | None = None,
) -> Result:
    curves = _compiled_curves() if tables is None else None
    tables = tables or load_tables()
    if hot_in_tubes is None:
        hot_in_tubes, _ = allocate_fluids(hot, cold)
    duty = prepare_duty(hot, cold)
    f_val = f_factor(hot.t_in, duty.th_out, cold.t_in, duty.tc_out, n_shells=n_shells)
    return _evaluate_core(
        hot, cold, n_tubes, length, baffle_ratio, baffle_cut, hot_in_tubes, layout,
        tube_od, tube_id, k_wall, n_passes, n_shells, head, tables, curves, duty, f_val,
    )


def design(hot: Stream, cold: Stream, hot_in_tubes: bool | None = None) -> Result | None:
    tables = load_tables()
    curves = _compiled_curves()
    if hot_in_tubes is None:
        hot_in_tubes, _ = allocate_fluids(hot, cold)
    duty = prepare_duty(hot, cold)

    n_shells = 1
    f_val = f_factor(hot.t_in, duty.th_out, cold.t_in, duty.tc_out, n_shells=1)
    while f_val < 0.75 and n_shells < MAX_SHELLS:
        n_shells += 1
        f_val = f_factor(hot.t_in, duty.th_out, cold.t_in, duty.tc_out, n_shells=n_shells)
    if f_val < 0.75:
        return None

    shell_dirty = (cold.dirty or cold.particulates) if hot_in_tubes else (hot.dirty or hot.particulates)
    layout = "square" if shell_dirty else "triangular"
    lengths = tuple(float(L) for L in tables["preferred_lengths_m"])
    return best_of([
        _evaluate_core(
            hot, cold, nt, length, bsr, 25, hot_in_tubes, layout, od, id_,
            45.0, np, n_shells, "split_ring_floating_head", tables, curves, duty, f_val,
        )
        for od, id_ in DESIGN_TUBES
        for np in (2, 4)
        for nt in DESIGN_TUBE_COUNTS
        if nt % np == 0
        for length in lengths
        for bsr in (0.25, 0.4, 0.6, 0.8)
    ])
