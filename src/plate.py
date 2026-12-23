"""Part 3: Gasketed plate-and-frame (Kakac & Liu procedure, v0.1 placeholder plate)."""

from __future__ import annotations

import math

from common import Result, Stream, balance, best_of, lmtd, simple_tac

# v0.4: replace with Kakac & Liu Table 11.2 + manufacturer plate catalog
PLATE_W, PLATE_L, PORT_D = 0.45, 1.20, 0.12
GAP, THICK, PHI, PLATE_AREA = 0.0035, 0.0006, 1.20, 0.54
C_H, N_EXP, K_P, M_EXP = 0.348, 0.663, 19.4, 0.589


def is_applicable(hot: Stream, cold: Stream) -> bool:
    return max(hot.pressure, cold.pressure) <= 2.5e6 and max(hot.t_in, cold.t_in) <= 150.0


def evaluate(hot: Stream, cold: Stream, n_plates: int) -> Result:
    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)

    de = 2 * GAP / PHI
    n_ch = max(n_plates - 1, 2)
    a_ch = GAP * PLATE_W
    fh, fc = hot.fluid, cold.fluid

    v_h = m_h / (fh.rho * (n_ch // 2) * a_ch)
    v_c = m_c / (fc.rho * (n_ch - n_ch // 2) * a_ch)
    re_h, re_c = fh.rho * v_h * de / fh.mu, fc.rho * v_c * de / fc.mu
    pr_h, pr_c = fh.cp * fh.mu / fh.k, fc.cp * fc.mu / fc.k

    h_h = C_H * re_h**N_EXP * pr_h ** (1 / 3) * fh.k / de
    h_c = C_H * re_c**N_EXP * pr_c ** (1 / 3) * fc.k / de
    u = 1.0 / (1 / h_h + THICK / 45.0 + 1 / h_c + hot.fouling + cold.fouling)

    a_prov = max(n_plates - 2, 1) * PLATE_AREA
    a_req = q / (u * dt_lm)
    od = (a_prov - a_req) / a_req

    a_port = math.pi * PORT_D**2 / 4
    f_h, f_c = K_P / max(re_h, 1) ** M_EXP, K_P / max(re_c, 1) ** M_EXP
    dp_h = 4 * f_h * (PLATE_L / de) * (0.5 * fh.rho * v_h**2) + 1.3 * (0.5 * fh.rho * (m_h / (fh.rho * a_port)) ** 2)
    dp_c = 4 * f_c * (PLATE_L / de) * (0.5 * fc.rho * v_c**2) + 1.3 * (0.5 * fc.rho * (m_c / (fc.rho * a_port)) ** 2)
    tac = simple_tac(a_prov, m_h / fh.rho, dp_h, m_c / fc.rho, dp_c, cost_per_m2=650.0)

    reason = ""
    if not (0.1 <= v_h <= 2.5 and 0.1 <= v_c <= 2.5):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    return Result("plate", f"N={n_plates}", a_prov, u, dp_h, dp_c, tac, not reason, reason)


def design(hot: Stream, cold: Stream) -> Result | None:
    if not is_applicable(hot, cold):
        return None
    return best_of([evaluate(hot, cold, n) for n in (11, 21, 31, 41, 51, 71)])
