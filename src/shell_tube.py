"""Shell-and-tube exchanger (Sinnott Vol. 6 Ch. 12 + workbook tables)."""

from __future__ import annotations

import json
import math
from pathlib import Path

from common import Result, Stream, balance, best_of, f_1shell, lmtd, overall_u, simple_tac
from properties import props_at

TABLES_FILE = Path(__file__).resolve().parents[1] / "data" / "shell_tube_tables.json"
MAX_ITER = 50
REL_TOL = 1e-4

# Pending real data: full BWG tube catalog & other layouts/passes (triangular 1.25 2p is verified).
TUBE_OD, TUBE_ID = 0.020, 0.016  # 20 mm OD / 16 mm ID from Excel Ex. 19.1


def load_tables() -> dict:
    return json.loads(TABLES_FILE.read_text(encoding="utf-8"))


def _interp_linear(xs: list[float], ys: list[float], x: float) -> float:
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    for (x1, y1), (x2, y2) in zip(zip(xs, ys), list(zip(xs, ys))[1:]):
        if x1 <= x <= x2:
            return y1 + (x - x1) * (y2 - y1) / (x2 - x1)
    return ys[-1]


def _interp_loglog(pts: list[tuple[float, float]], x: float) -> float:
    if x <= pts[0][0]:
        return pts[0][1]
    if x >= pts[-1][0]:
        return pts[-1][1]
    for (x1, y1), (x2, y2) in zip(pts, pts[1:]):
        if x1 <= x <= x2:
            t = (math.log(x) - math.log(x1)) / (math.log(x2) - math.log(x1))
            return math.exp(math.log(y1) + t * (math.log(y2) - math.log(y1)))
    return pts[-1][1]


def _lookup_shell_factor(table: dict, re: float, baffle_cut: int = 25) -> float:
    idx = table["baffle_cuts"].index(baffle_cut) + 1
    pts = [(float(row[0]), float(row[idx])) for row in table["rows"]]
    return _interp_loglog(pts, re)


def _lookup_tube_jh(table: dict, re: float, l_over_d: float) -> float:
    lds = [float(v) for v in table["l_over_d"]]
    pts = [
        (float(row[0]), _interp_linear(lds, [float(v) for v in row[1:]], l_over_d))
        for row in table["rows"]
    ]
    return _interp_loglog(pts, re)


def _clearance_m(tables: dict, db_m: float, head: str = "split_ring_floating_head") -> float:
    c = tables["clearance_mm"]
    return _interp_linear(c["db_m"], c[head], db_m) / 1000.0


def evaluate(
    hot: Stream,
    cold: Stream,
    n_tubes: int,
    length: float,
    baffle_ratio: float,
    baffle_cut: int = 25,
    hot_in_tubes: bool = True,
    k_wall: float = 45.0,
    n_passes: int = 2,
    tables: dict | None = None,
) -> Result:
    tables = tables or load_tables()
    bc = tables["bundle_constants"]["triangular_1.25_2p"]
    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)
    f_val = f_1shell(hot.t_in, th_out, cold.t_in, tc_out)
    th_m = 0.5 * (hot.t_in + th_out)
    tc_m = 0.5 * (cold.t_in + tc_out)
    fh = props_at(hot, th_m)
    fc = props_at(cold, tc_m)

    pitch = 1.25 * TUBE_OD
    d_b = TUBE_OD * (n_tubes / bc["K1"]) ** (1 / bc["n1"])
    d_s = d_b + _clearance_m(tables, d_b)
    l_b = baffle_ratio * d_s

    if hot_in_tubes:
        s_t, f_t, m_t, t_t_m = hot, fh, m_h, th_m
        s_s, f_s, m_s, t_s_m = cold, fc, m_c, tc_m
    else:
        s_t, f_t, m_t, t_t_m = cold, fc, m_c, tc_m
        s_s, f_s, m_s, t_s_m = hot, fh, m_h, th_m

    a_t = (n_tubes / n_passes) * math.pi * TUBE_ID**2 / 4
    v_t = m_t / (f_t.rho * a_t)
    re_t = f_t.rho * v_t * TUBE_ID / f_t.mu
    pr_t = f_t.cp * f_t.mu / f_t.k

    de_s = (1.10 / TUBE_OD) * (pitch**2 - 0.917 * TUBE_OD**2)
    a_s = ((pitch - TUBE_OD) / pitch) * d_s * l_b
    v_s = m_s / (f_s.rho * a_s)
    re_s = f_s.rho * v_s * de_s / f_s.mu
    pr_s = f_s.cp * f_s.mu / f_s.k

    jh_t = _lookup_tube_jh(tables["tube_jh"], re_t, length / TUBE_ID)
    jf_t = _interp_loglog([(float(r[0]), float(r[1])) for r in tables["tube_jf"]], re_t)
    jh_s = _lookup_shell_factor(tables["shell_jh"], re_s, baffle_cut)
    jf_s = _lookup_shell_factor(tables["shell_jf"], re_s, baffle_cut)

    # Iterate wall temperature Tw and viscosity correction mu/mu_w (Sinnott Ch. 12)
    tw = 0.5 * (th_m + tc_m)
    u_prev = u = h_t = h_s = 0.0
    mu_r_t = mu_r_s = 1.0
    for _ in range(MAX_ITER):
        mu_r_t = f_t.mu / props_at(s_t, tw).mu
        mu_r_s = f_s.mu / props_at(s_s, tw).mu
        h_t = jh_t * re_t * pr_t ** (1 / 3) * (mu_r_t**0.14) * f_t.k / TUBE_ID
        h_s = jh_s * re_s * pr_s ** (1 / 3) * (mu_r_s**0.14) * f_s.k / de_s
        u = overall_u(h_t, h_s, s_t.fouling, s_s.fouling, TUBE_ID, TUBE_OD, k_wall)
        h_io = h_t * (TUBE_ID / TUBE_OD)
        tw = (h_io * t_t_m + h_s * t_s_m) / (h_io + h_s)
        if u_prev and abs(u - u_prev) / u_prev < REL_TOL:
            break
        u_prev = u

    a_req = q / (u * f_val * dt_lm) if f_val > 0 else math.inf
    a_prov = n_tubes * math.pi * TUBE_OD * length
    od = (a_prov - a_req) / a_req if math.isfinite(a_req) else -1.0

    m_exp = 0.25 if re_t <= 2100 else 0.14
    dp_t = n_passes * (8 * jf_t * (length / TUBE_ID) * (mu_r_t**-m_exp) + 2.5) * (0.5 * f_t.rho * v_t**2)
    dp_s = 8 * jf_s * (d_s / de_s) * (length / l_b) * (0.5 * f_s.rho * v_s**2) * (mu_r_s**-0.14)

    dp_h, dp_c = (dp_t, dp_s) if hot_in_tubes else (dp_s, dp_t)
    tac = simple_tac(a_prov, m_h / fh.rho, dp_h, m_c / fc.rho, dp_c, cost_per_m2=1200.0)

    reason = ""
    if f_val < 0.80:
        reason = "f_factor"
    elif not (0.5 <= v_t <= 3.0 and 0.2 <= v_s <= 2.0):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    return Result(
        "shell_tube",
        f"Nt={n_tubes} L={length}m lB/Ds={baffle_ratio}",
        a_prov,
        u,
        dp_h,
        dp_c,
        tac,
        not reason,
        reason,
    )


def design(hot: Stream, cold: Stream, hot_in_tubes: bool = True) -> Result | None:
    tables = load_tables()
    candidates = [
        evaluate(hot, cold, nt, length, bsr, hot_in_tubes=hot_in_tubes, tables=tables)
        for nt in (24, 48, 80, 120, 160)
        for length in (1.83, 2.44, 3.66, 4.88)
        for bsr in (0.3, 0.5, 0.8)
    ]
    return best_of(candidates)
