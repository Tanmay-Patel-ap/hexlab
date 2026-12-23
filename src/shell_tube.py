"""Part 2: Shell-and-tube (Sinnott Ch. 12 procedure, v0.1 placeholder curves)."""

from __future__ import annotations

import math

from common import Result, Stream, balance, best_of, f_1shell, lmtd, overall_u, simple_tac

# v0.3: replace with real Sinnott Table 12.3, 12.4, Fig. 12.10, 12.23 & 12.30
TUBE_OD, TUBE_ID = 0.01905, 0.01483
K1, N1, CLEARANCE = 0.249, 2.207, 0.055  # triangular 2-pass, floating head


def _jh_jf_stub(re: float) -> tuple[float, float]:
    # v0.3: replace with digitised Sinnott curves
    return 0.0045, 0.04


def evaluate(hot: Stream, cold: Stream, n_tubes: int, length: float, baffle_ratio: float) -> Result:
    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)
    f_val = f_1shell(hot.t_in, th_out, cold.t_in, tc_out)

    pitch = 1.25 * TUBE_OD
    d_b = TUBE_OD * (n_tubes / K1) ** (1 / N1)
    d_s = d_b + CLEARANCE
    l_b = baffle_ratio * d_s

    # Hot in tubes, cold in shell (v0.2+: rule-based allocation)
    fh, fc = hot.fluid, cold.fluid
    a_t = (n_tubes / 2) * math.pi * TUBE_ID**2 / 4
    v_t = m_h / (fh.rho * a_t)
    re_t, pr_t = fh.rho * v_t * TUBE_ID / fh.mu, fh.cp * fh.mu / fh.k

    de_s = (1.10 / TUBE_OD) * (pitch**2 - 0.917 * TUBE_OD**2)
    a_s = ((pitch - TUBE_OD) / pitch) * d_s * l_b
    v_s = m_c / (fc.rho * a_s)
    re_s, pr_s = fc.rho * v_s * de_s / fc.mu, fc.cp * fc.mu / fc.k

    jh_s, jf_s = _jh_jf_stub(re_s)
    h_t = (0.027 * re_t**0.8 * pr_t ** (1 / 3)) * fh.k / TUBE_ID
    h_s = jh_s * re_s * pr_s ** (1 / 3) * fc.k / de_s
    u = overall_u(h_t, h_s, hot.fouling, cold.fouling, TUBE_ID, TUBE_OD)

    a_req = q / (u * f_val * dt_lm) if f_val > 0 else math.inf
    a_prov = n_tubes * math.pi * TUBE_OD * length
    od = (a_prov - a_req) / a_req if math.isfinite(a_req) else -1.0

    dp_t = 2 * (8 * 0.004 * (length / TUBE_ID) + 2.5) * (0.5 * fh.rho * v_t**2)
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
    candidates = [
        evaluate(hot, cold, nt, length, bsr)
        for nt in (24, 48, 80, 120, 160)
        for length in (1.83, 2.44, 3.66)
        for bsr in (0.3, 0.5, 0.8)
    ]
    return best_of(candidates)
