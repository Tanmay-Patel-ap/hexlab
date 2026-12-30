from __future__ import annotations

import json
import math
from functools import lru_cache
from pathlib import Path

from common import Duty, Result, Stream, allocate_fluids, best_of, cost_warnings, estimate_tac, overall_u, prepare_duty
from properties import props_at

PIPES_FILE = Path(__file__).resolve().parents[1] / "data" / "pipes_double_pipe.json"
MAX_ITER = 50
REL_TOL = 1e-4


@lru_cache(maxsize=1)
def load_pipes() -> tuple[dict, ...]:
    data = json.loads(PIPES_FILE.read_text(encoding="utf-8"))
    if not data.get("source"):
        raise ValueError("pipes_double_pipe.json is missing 'source'.")
    return tuple(data["combinations"])


def _nusselt(re: float, pr: float, d: float, length: float, mu_ratio: float) -> float:
    if re <= 0 or pr <= 0 or d <= 0 or length <= 0 or mu_ratio <= 0:
        raise ValueError("Re, Pr, diameter, length, and mu_ratio must be positive.")
    visc = mu_ratio**0.14
    if re <= 2100:
        return max(3.66, 1.86 * (re * pr * d / length) ** (1 / 3) * visc)
    if re < 10000:
        return 0.116 * (re ** (2 / 3) - 125.0) * pr ** (1 / 3) * (1.0 + (d / length) ** (2 / 3)) * visc
    return 0.027 * re**0.8 * pr ** (1 / 3) * visc


def _f_kern_pipe(re: float) -> float:
    return 16.0 / max(re, 1.0) if re <= 2100 else 0.0035 + 0.264 / re**0.42


def _f_kern_annulus(re: float, d_o: float, d_s: float) -> float:
    if d_o <= 0 or d_s <= d_o:
        raise ValueError("Annulus requires 0 < inner_od_m < outer_id_m.")
    if re <= 2100:
        k = d_o / d_s
        return (16.0 / max(re, 1.0)) * (1 - k) ** 2 / (1 + k * k + (1 - k * k) / math.log(k))
    return 0.0035 + 0.264 / re**0.42


def _evaluate_core(
    hot: Stream, cold: Stream, pipe: dict, hairpin_len: float, n_series: int, n_par: int,
    hot_in_annulus: bool, k_wall: float, duty: Duty,
) -> Result:
    if hairpin_len <= 0 or n_series < 1 or n_par < 1 or k_wall <= 0:
        raise ValueError("hairpin_len, n_series, n_par, and k_wall must be positive.")
    d_o, d_i, d_s = float(pipe["inner_od_m"]), float(pipe["inner_id_m"]), float(pipe["outer_id_m"])
    if d_i <= 0 or d_o <= d_i or d_s <= d_o:
        raise ValueError("Pipe diameters must satisfy 0 < inner_id_m < inner_od_m < outer_id_m.")

    length = 2.0 * hairpin_len * n_series
    a_pipe = math.pi * d_i**2 / 4.0
    a_ann = math.pi * (d_s**2 - d_o**2) / 4.0
    de_ht = (d_s**2 - d_o**2) / d_o
    de_f = d_s - d_o

    if hot_in_annulus:
        s_ann, f_ann, m_ann, t_ann = hot, duty.fh, duty.m_h, duty.th_m
        s_in, f_in, m_in, t_in_m = cold, duty.fc, duty.m_c, duty.tc_m
    else:
        s_ann, f_ann, m_ann, t_ann = cold, duty.fc, duty.m_c, duty.tc_m
        s_in, f_in, m_in, t_in_m = hot, duty.fh, duty.m_h, duty.th_m

    v_ann = (m_ann / n_par) / (f_ann.rho * a_ann)
    v_in = (m_in / n_par) / (f_in.rho * a_pipe)
    re_ann = f_ann.rho * v_ann * de_ht / f_ann.mu
    re_ann_f = f_ann.rho * v_ann * de_f / f_ann.mu
    re_in = f_in.rho * v_in * d_i / f_in.mu
    pr_ann = f_ann.cp * f_ann.mu / f_ann.k
    pr_in = f_in.cp * f_in.mu / f_in.k

    tw = 0.5 * (duty.th_m + duty.tc_m)
    has_var_mu = bool(s_ann.coolprop_name or s_in.coolprop_name)
    u_prev = u = 0.0
    mu_r_ann = mu_r_in = 1.0
    converged = False
    for _ in range(MAX_ITER):
        mu_r_ann = f_ann.mu / props_at(s_ann, tw).mu
        mu_r_in = f_in.mu / props_at(s_in, tw).mu
        h_ann = _nusselt(re_ann, pr_ann, de_ht, length, mu_r_ann) * f_ann.k / de_ht
        h_in = _nusselt(re_in, pr_in, d_i, length, mu_r_in) * f_in.k / d_i
        u = overall_u(h_in, h_ann, s_in.fouling, s_ann.fouling, d_i, d_o, k_wall)
        if not has_var_mu or (u_prev and abs(u - u_prev) / u_prev < REL_TOL):
            converged = True
            break
        h_io = h_in * (d_i / d_o)
        tw = (h_io * t_in_m + h_ann * t_ann) / (h_io + h_ann)
        u_prev = u

    a_req = duty.q / (u * duty.dt_lm)
    a_prov = math.pi * d_o * length * n_par
    od = (a_prov - a_req) / a_req

    phi_in = mu_r_in ** (0.25 if re_in <= 2100 else 0.14)
    phi_ann = mu_r_ann ** (0.25 if re_ann_f <= 2100 else 0.14)
    dp_in = 4.0 * _f_kern_pipe(re_in) * (length / d_i) * (0.5 * f_in.rho * v_in**2) / phi_in
    dp_ann = (
        4.0 * _f_kern_annulus(re_ann_f, d_o, d_s) * (length / de_f) * (0.5 * f_ann.rho * v_ann**2) / phi_ann
        + n_series * 4.0 * (0.5 * f_ann.rho * v_ann**2)
    )
    v_h, v_c, dp_h, dp_c = (v_ann, v_in, dp_ann, dp_in) if hot_in_annulus else (v_in, v_ann, dp_in, dp_ann)
    tac = estimate_tac("double_pipe", a_prov, duty.m_h / duty.fh.rho, dp_h, duty.m_c / duty.fc.rho, dp_c)

    reason = ""
    if not (0.5 <= v_h <= 3.0 and 0.5 <= v_c <= 3.0):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    warns = cost_warnings("double_pipe", a_prov)
    if not converged:
        warns += (f"Tw/U iteration did not reach {REL_TOL:.0e} within {MAX_ITER} iterations.",)
    return Result("double_pipe", f"{pipe['label']} L={hairpin_len:.2f}m {n_series}s/{n_par}p", a_prov, u, dp_h, dp_c, tac, not reason, reason, warns)


def evaluate(
    hot: Stream, cold: Stream, pipe: dict, hairpin_len: float, n_series: int,
    n_par: int = 1, hot_in_annulus: bool = True, k_wall: float = 45.0,
) -> Result:
    return _evaluate_core(hot, cold, pipe, hairpin_len, n_series, n_par, hot_in_annulus, k_wall, prepare_duty(hot, cold))


def design(hot: Stream, cold: Stream) -> Result | None:
    duty = prepare_duty(hot, cold)
    forced = (
        hot.corrosive != cold.corrosive
        or hot.dirty != cold.dirty
        or hot.particulates != cold.particulates
        or abs(hot.fouling - cold.fouling) > 0.2 * max(hot.fouling, cold.fouling, 1e-9)
        or abs(hot.pressure - cold.pressure) > 0.2 * max(hot.pressure, cold.pressure, 1e-9)
        or abs(hot.allowed_dp - cold.allowed_dp) > 0.2 * max(hot.allowed_dp, cold.allowed_dp, 1e-9)
    )
    sides: tuple[bool, ...] = (not allocate_fluids(hot, cold)[0],) if forced else (True, False)
    return best_of([
        _evaluate_core(hot, cold, pipe, length, n_s, n_p, ann, 45.0, duty)
        for ann in sides
        for pipe in load_pipes()
        for length in (3.66, 4.88, 6.10)
        for n_s in (1, 2, 3, 4, 6, 8, 10)
        for n_p in (1, 2)
    ])
