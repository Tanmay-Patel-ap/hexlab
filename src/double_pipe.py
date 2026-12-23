"""Part 1: Double-pipe hairpin (Kern Ch. 6 procedure, v0.1 placeholder sizes)."""

from __future__ import annotations

import math

from common import Result, Stream, balance, best_of, lmtd, overall_u, simple_tac

# v0.1 placeholder IPS pairs: (label, inner_od, inner_id, outer_id) [m]
PIPES = [
    ("2x1.25", 0.0422, 0.0351, 0.0525),
    ("3x2", 0.0603, 0.0525, 0.0779),
]


def _h_st(re: float, pr: float, k: float, d: float, length: float) -> float:
    # v0.2: add mu/mu_w wall-temperature iteration
    nu = 0.027 * re**0.8 * pr ** (1 / 3) if re >= 2100 else max(3.66, 1.86 * (re * pr * d / length) ** (1 / 3))
    return nu * k / d


def _f_kern(re: float) -> float:
    return 16 / max(re, 1) if re < 2100 else 0.0035 + 0.264 / re**0.42


def evaluate(hot: Stream, cold: Stream, pipe: tuple, hairpin_len: float, n_series: int, n_par: int = 1) -> Result:
    label, d_o, d_i, d_s = pipe
    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)

    length = 2 * hairpin_len * n_series
    a_pipe = math.pi * d_i**2 / 4
    a_ann = math.pi * (d_s**2 - d_o**2) / 4
    de_ht = (d_s**2 - d_o**2) / d_o
    de_f = d_s - d_o

    fh, fc = hot.fluid, cold.fluid
    v_h, v_c = (m_h / n_par) / (fh.rho * a_ann), (m_c / n_par) / (fc.rho * a_pipe)
    re_h, re_c = fh.rho * v_h * de_ht / fh.mu, fc.rho * v_c * d_i / fc.mu
    pr_h, pr_c = fh.cp * fh.mu / fh.k, fc.cp * fc.mu / fc.k

    h_h = _h_st(re_h, pr_h, fh.k, de_ht, length)
    h_c = _h_st(re_c, pr_c, fc.k, d_i, length)
    u = overall_u(h_c, h_h, cold.fouling, hot.fouling, d_i, d_o)

    a_req = q / (u * dt_lm)
    a_prov = math.pi * d_o * length * n_par
    od = (a_prov - a_req) / a_req

    dp_c = 4 * _f_kern(re_c) * (length / d_i) * (0.5 * fc.rho * v_c**2)
    dp_h = 4 * _f_kern(re_h) * (length / de_f) * (0.5 * fh.rho * v_h**2) + n_series * 3.0 * (0.5 * fh.rho * v_h**2)
    tac = simple_tac(a_prov, m_h / fh.rho, dp_h, m_c / fc.rho, dp_c, cost_per_m2=900.0)

    reason = ""
    if not (0.5 <= v_h <= 3.0 and 0.5 <= v_c <= 3.0):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    return Result("double_pipe", f"{label} L={hairpin_len}m {n_series}s/{n_par}p", a_prov, u, dp_h, dp_c, tac, not reason, reason)


def design(hot: Stream, cold: Stream) -> Result | None:
    candidates = [
        evaluate(hot, cold, pipe, length, n_s, n_p)
        for pipe in PIPES
        for length in (3.0, 4.5, 6.0)
        for n_s in (2, 4, 6, 8, 10)
        for n_p in (1, 2)
    ]
    return best_of(candidates)
