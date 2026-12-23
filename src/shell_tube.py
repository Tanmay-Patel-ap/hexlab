"""Shell-and-tube exchanger (Sinnott Ch. 12 using workbook jh/jf and clearance tables)."""

from __future__ import annotations

import json
import math
from pathlib import Path

from common import Result, Stream, balance, best_of, f_1shell, lmtd, overall_u, simple_tac
from properties import props_at

TABLES_FILE = Path(__file__).resolve().parents[1] / "data" / "shell_tube_tables.json"

# Pending real data: standard BWG tube catalog & other layouts/passes (triangular 1.25 2p is verified).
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
    pts = []
    for row in table["rows"]:
        val = _interp_linear(lds, [float(v) for v in row[1:]], l_over_d)
        pts.append((float(row[0]), val))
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
    tables: dict | None = None,
) -> Result:
    tables = tables or load_tables()
    bc = tables["bundle_constants"]["triangular_1.25_2p"]
    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)
    f_val = f_1shell(hot.t_in, th_out, cold.t_in, tc_out)
    fh = props_at(hot, 0.5 * (hot.t_in + th_out))
    fc = props_at(cold, 0.5 * (cold.t_in + tc_out))

    pitch = 1.25 * TUBE_OD
    d_b = TUBE_OD * (n_tubes / bc["K1"]) ** (1 / bc["n1"])
    d_s = d_b + _clearance_m(tables, d_b)
    l_b = baffle_ratio * d_s

    # Hot in tubes, cold in shell (rule-based allocation pending)
    a_t = (n_tubes / 2) * math.pi * TUBE_ID**2 / 4
    v_t = m_h / (fh.rho * a_t)
    re_t, pr_t = fh.rho * v_t * TUBE_ID / fh.mu, fh.cp * fh.mu / fh.k

    de_s = (1.10 / TUBE_OD) * (pitch**2 - 0.917 * TUBE_OD**2)
    a_s = ((pitch - TUBE_OD) / pitch) * d_s * l_b
    v_s = m_c / (fc.rho * a_s)
    re_s, pr_s = fc.rho * v_s * de_s / fc.mu, fc.cp * fc.mu / fc.k

    jh_t = _lookup_tube_jh(tables["tube_jh"], re_t, length / TUBE_ID)
    jf_t = _interp_loglog([(float(r[0]), float(r[1])) for r in tables["tube_jf"]], re_t)
    jh_s = _lookup_shell_factor(tables["shell_jh"], re_s, baffle_cut)
    jf_s = _lookup_shell_factor(tables["shell_jf"], re_s, baffle_cut)

    h_t = jh_t * re_t * pr_t ** (1 / 3) * fh.k / TUBE_ID
    h_s = jh_s * re_s * pr_s ** (1 / 3) * fc.k / de_s
    u = overall_u(h_t, h_s, hot.fouling, cold.fouling, TUBE_ID, TUBE_OD)

    a_req = q / (u * f_val * dt_lm) if f_val > 0 else math.inf
    a_prov = n_tubes * math.pi * TUBE_OD * length
    od = (a_prov - a_req) / a_req if math.isfinite(a_req) else -1.0

    dp_t = 2 * (8 * jf_t * (length / TUBE_ID) + 2.5) * (0.5 * fh.rho * v_t**2)
    dp_s = 8 * jf_s * (d_s / de_s) * (length / l_b) * (0.5 * fc.rho * v_s**2)
    tac = simple_tac(a_prov, m_h / fh.rho, dp_t, m_c / fc.rho, dp_s, cost_per_m2=1200.0)

    reason = ""
    if f_val < 0.80:
        reason = "f_factor"
    elif not (0.5 <= v_t <= 3.0 and 0.2 <= v_s <= 2.0):
        reason = "velocity"
    elif dp_t > hot.allowed_dp or dp_s > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    return Result("shell_tube", f"Nt={n_tubes} L={length}m lB/Ds={baffle_ratio}", a_prov, u, dp_t, dp_s, tac, not reason, reason)


def design(hot: Stream, cold: Stream) -> Result | None:
    tables = load_tables()
    candidates = [
        evaluate(hot, cold, nt, length, bsr, tables=tables)
        for nt in (24, 48, 80, 120, 160)
        for length in (1.83, 2.44, 3.66, 4.88)
        for bsr in (0.3, 0.5, 0.8)
    ]
    return best_of(candidates)
