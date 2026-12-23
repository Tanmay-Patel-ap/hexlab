"""Shell-and-tube exchanger (Sinnott Vol. 6 Ch. 12 + Tables 12.3, 12.4 & workbook curves)."""

from __future__ import annotations

import json
import math
from pathlib import Path

from common import Result, Stream, balance, best_of, f_1shell, lmtd, overall_u, simple_tac
from properties import props_at

TABLES_FILE = Path(__file__).resolve().parents[1] / "data" / "shell_tube_tables.json"
MAX_ITER = 50
REL_TOL = 1e-4

# Default trial tube size from Sinnott Table 12.3 (20 mm OD x 2.0 mm wall = 16 mm ID)
TUBE_OD, TUBE_ID = 0.020, 0.016


def load_tables() -> dict:
    return json.loads(TABLES_FILE.read_text(encoding="utf-8"))


def allocate_fluids(hot: Stream, cold: Stream) -> tuple[bool, list[str]]:
    """Return (hot_in_tubes, reasons) following Sinnott Vol. 6 §12.7.1 priority order."""
    if hot.corrosive and not cold.corrosive:
        return True, ["Hot in tubes: more corrosive stream (reduces alloy shell cost)."]
    if cold.corrosive and not hot.corrosive:
        return False, ["Cold in tubes: more corrosive stream (reduces alloy shell cost)."]
    if hot.dirty and not cold.dirty:
        return True, ["Hot in tubes: higher fouling tendency (easier cleaning & velocity control)."]
    if cold.dirty and not hot.dirty:
        return False, ["Cold in tubes: higher fouling tendency (easier cleaning & velocity control)."]
    if hot.fouling > cold.fouling * 1.2:
        return True, ["Hot in tubes: higher fouling resistance."]
    if cold.fouling > hot.fouling * 1.2:
        return False, ["Cold in tubes: higher fouling resistance."]
    if hot.pressure > cold.pressure * 1.2:
        return True, ["Hot in tubes: higher operating pressure (cheaper than thick shell)."]
    if cold.pressure > hot.pressure * 1.2:
        return False, ["Cold in tubes: higher operating pressure (cheaper than thick shell)."]
    if hot.allowed_dp < cold.allowed_dp * 0.8:
        return True, ["Hot in tubes: tighter allowed pressure drop."]
    if cold.allowed_dp < hot.allowed_dp * 0.8:
        return False, ["Cold in tubes: tighter allowed pressure drop."]
    if hot.t_in >= cold.t_in:
        return True, ["Hot in tubes: hotter stream lowers shell surface temperature / heat loss."]
    return False, ["Cold in tubes: default allocation."]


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
    hot_in_tubes: bool | None = None,
    layout: str = "triangular",
    tube_od: float = TUBE_OD,
    tube_id: float = TUBE_ID,
    k_wall: float = 45.0,
    n_passes: int = 2,
    head: str = "split_ring_floating_head",
    tables: dict | None = None,
) -> Result:
    tables = tables or load_tables()
    bc = tables["bundle_constants"][f"{layout}_1.25_{n_passes}p"]
    if hot_in_tubes is None:
        hot_in_tubes, _ = allocate_fluids(hot, cold)

    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)
    f_val = f_1shell(hot.t_in, th_out, cold.t_in, tc_out)
    th_m = 0.5 * (hot.t_in + th_out)
    tc_m = 0.5 * (cold.t_in + tc_out)
    fh = props_at(hot, th_m)
    fc = props_at(cold, tc_m)

    pitch = 1.25 * tube_od
    d_b = tube_od * (n_tubes / bc["K1"]) ** (1 / bc["n1"])
    d_s = d_b + _clearance_m(tables, d_b, head)
    l_b = baffle_ratio * d_s

    if hot_in_tubes:
        s_t, f_t, m_t, t_t_m = hot, fh, m_h, th_m
        s_s, f_s, m_s, t_s_m = cold, fc, m_c, tc_m
    else:
        s_t, f_t, m_t, t_t_m = cold, fc, m_c, tc_m
        s_s, f_s, m_s, t_s_m = hot, fh, m_h, th_m

    a_t = (n_tubes / n_passes) * math.pi * tube_id**2 / 4
    v_t = m_t / (f_t.rho * a_t)
    re_t = f_t.rho * v_t * tube_id / f_t.mu
    pr_t = f_t.cp * f_t.mu / f_t.k

    # Sinnott Eqs. 12.22 (square) & 12.23 (triangular)
    if layout == "square":
        de_s = (1.27 / tube_od) * (pitch**2 - 0.785 * tube_od**2)
    else:
        de_s = (1.10 / tube_od) * (pitch**2 - 0.917 * tube_od**2)
    a_s = ((pitch - tube_od) / pitch) * d_s * l_b
    v_s = m_s / (f_s.rho * a_s)
    re_s = f_s.rho * v_s * de_s / f_s.mu
    pr_s = f_s.cp * f_s.mu / f_s.k

    jh_t = _lookup_tube_jh(tables["tube_jh"], re_t, length / tube_id)
    jf_t = _interp_loglog([(float(r[0]), float(r[1])) for r in tables["tube_jf"]], re_t)
    jh_s = _lookup_shell_factor(tables["shell_jh"], re_s, baffle_cut)
    jf_s = _lookup_shell_factor(tables["shell_jf"], re_s, baffle_cut)

    tw = 0.5 * (th_m + tc_m)
    u_prev = u = h_t = h_s = 0.0
    mu_r_t = mu_r_s = 1.0
    for _ in range(MAX_ITER):
        mu_r_t = f_t.mu / props_at(s_t, tw).mu
        mu_r_s = f_s.mu / props_at(s_s, tw).mu
        h_t = jh_t * re_t * pr_t ** (1 / 3) * (mu_r_t**0.14) * f_t.k / tube_id
        h_s = jh_s * re_s * pr_s ** (1 / 3) * (mu_r_s**0.14) * f_s.k / de_s
        u = overall_u(h_t, h_s, s_t.fouling, s_s.fouling, tube_id, tube_od, k_wall)
        h_io = h_t * (tube_id / tube_od)
        tw = (h_io * t_t_m + h_s * t_s_m) / (h_io + h_s)
        if u_prev and abs(u - u_prev) / u_prev < REL_TOL:
            break
        u_prev = u

    a_req = q / (u * f_val * dt_lm) if f_val > 0 else math.inf
    a_prov = n_tubes * math.pi * tube_od * length
    od = (a_prov - a_req) / a_req if math.isfinite(a_req) else -1.0

    m_exp = 0.25 if re_t <= 2100 else 0.14
    dp_t = n_passes * (8 * jf_t * (length / tube_id) * (mu_r_t**-m_exp) + 2.5) * (0.5 * f_t.rho * v_t**2)
    dp_s = 8 * jf_s * (d_s / de_s) * (length / l_b) * (0.5 * f_s.rho * v_s**2) * (mu_r_s**-0.14)

    dp_h, dp_c = (dp_t, dp_s) if hot_in_tubes else (dp_s, dp_t)
    tac = simple_tac(a_prov, m_h / fh.rho, dp_h, m_c / fc.rho, dp_c, cost_per_m2=1200.0)

    reason = ""
    if f_val < 0.75:  # Sinnott Vol. 6 §12.6 economic limit
        reason = "f_factor"
    elif not (0.5 <= v_t <= 4.0 and 0.3 <= v_s <= 1.5):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    side = "H-in-T" if hot_in_tubes else "C-in-T"
    return Result(
        "shell_tube",
        f"Nt={n_tubes} {int(tube_od*1000)}mm {layout[:3]} {n_passes}p L={length}m lB/Ds={baffle_ratio} ({side})",
        a_prov,
        u,
        dp_h,
        dp_c,
        tac,
        not reason,
        reason,
    )


def design(hot: Stream, cold: Stream, hot_in_tubes: bool | None = None) -> Result | None:
    tables = load_tables()
    if hot_in_tubes is None:
        hot_in_tubes, _ = allocate_fluids(hot, cold)
    # Use square pitch when shell fluid is dirty/fouling so exterior can be cleaned mechanically
    shell_dirty = cold.dirty if hot_in_tubes else hot.dirty
    layout = "square" if shell_dirty else "triangular"
    tubes = [(0.016, 0.0128), (0.020, 0.016), (0.025, 0.021)]  # Sinnott Table 12.3 market sizes (m)
    lengths = [float(L) for L in tables["preferred_lengths_m"][:5]]  # 1.83..6.10 m
    candidates = [
        evaluate(
            hot, cold, nt, length, bsr,
            hot_in_tubes=hot_in_tubes, layout=layout,
            tube_od=od, tube_id=id_, n_passes=np, tables=tables,
        )
        for od, id_ in tubes
        for np in (2, 4)
        for nt in (24, 48, 80, 120, 160)
        for length in lengths
        for bsr in (0.25, 0.4, 0.6, 0.8)
    ]
    return best_of(candidates)
