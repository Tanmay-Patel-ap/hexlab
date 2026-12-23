"""Double-pipe hairpin exchanger (Kern Ch. 6 + ASME B36.10 Sch 40 pipe data)."""

from __future__ import annotations

import json
import math
from pathlib import Path

from common import Result, Stream, balance, best_of, lmtd, overall_u, simple_tac
from properties import props_at

PIPES_FILE = Path(__file__).resolve().parents[1] / "data" / "pipes_double_pipe.json"
MAX_ITER = 50
REL_TOL = 1e-4


def load_pipes() -> list[dict]:
    data = json.loads(PIPES_FILE.read_text(encoding="utf-8"))
    if not data.get("source"):
        raise ValueError("pipes_double_pipe.json is missing 'source'.")
    return data["combinations"]


def _nusselt(re: float, pr: float, d: float, length: float, mu_ratio: float) -> float:
    visc = mu_ratio**0.14
    if re <= 2100:
        # Sieder-Tate laminar
        return max(3.66, 1.86 * (re * pr * d / length) ** (1 / 3) * visc)
    if re < 10000:
        # Hausen transition
        return 0.116 * (re ** (2 / 3) - 125.0) * pr ** (1 / 3) * (1.0 + (d / length) ** (2 / 3)) * visc
    # Sieder-Tate turbulent (Kern Ch. 6)
    return 0.027 * re**0.8 * pr ** (1 / 3) * visc


def _f_kern_pipe(re: float) -> float:
    if re <= 2100:
        return 16.0 / max(re, 1.0)
    return 0.0035 + 0.264 / re**0.42


def _f_kern_annulus(re: float, d_o: float, d_s: float) -> float:
    if re <= 2100:
        k = d_o / d_s
        geom = (1 - k) ** 2 / (1 + k * k + (1 - k * k) / math.log(k))
        return (16.0 / max(re, 1.0)) * geom
    return 0.0035 + 0.264 / re**0.42


def evaluate(
    hot: Stream,
    cold: Stream,
    pipe: dict,
    hairpin_len: float,
    n_series: int,
    n_par: int = 1,
    hot_in_annulus: bool = True,
    k_wall: float = 45.0,
) -> Result:
    d_o = pipe["inner_od_m"]
    d_i = pipe["inner_id_m"]
    d_s = pipe["outer_id_m"]

    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)
    th_m = 0.5 * (hot.t_in + th_out)
    tc_m = 0.5 * (cold.t_in + tc_out)

    fh = props_at(hot, th_m)
    fc = props_at(cold, tc_m)

    length = 2.0 * hairpin_len * n_series
    a_pipe = math.pi * d_i**2 / 4.0
    a_ann = math.pi * (d_s**2 - d_o**2) / 4.0
    de_ht = (d_s**2 - d_o**2) / d_o
    de_f = d_s - d_o

    if hot_in_annulus:
        s_ann, f_ann, m_ann, t_ann = hot, fh, m_h, th_m
        s_in, f_in, m_in, t_in_m = cold, fc, m_c, tc_m
    else:
        s_ann, f_ann, m_ann, t_ann = cold, fc, m_c, tc_m
        s_in, f_in, m_in, t_in_m = hot, fh, m_h, th_m

    v_ann = (m_ann / n_par) / (f_ann.rho * a_ann)
    v_in = (m_in / n_par) / (f_in.rho * a_pipe)
    re_ann = f_ann.rho * v_ann * de_ht / f_ann.mu
    re_ann_f = f_ann.rho * v_ann * de_f / f_ann.mu
    re_in = f_in.rho * v_in * d_i / f_in.mu
    pr_ann = f_ann.cp * f_ann.mu / f_ann.k
    pr_in = f_in.cp * f_in.mu / f_in.k

    # Iterate wall temperature Tw and Sieder-Tate viscosity ratio mu/mu_w
    tw = 0.5 * (th_m + tc_m)
    u_prev = u = h_ann = h_in = 0.0
    mu_r_ann = mu_r_in = 1.0
    for _ in range(MAX_ITER):
        mu_r_ann = f_ann.mu / props_at(s_ann, tw).mu
        mu_r_in = f_in.mu / props_at(s_in, tw).mu
        h_ann = _nusselt(re_ann, pr_ann, de_ht, length, mu_r_ann) * f_ann.k / de_ht
        h_in = _nusselt(re_in, pr_in, d_i, length, mu_r_in) * f_in.k / d_i
        u = overall_u(h_in, h_ann, s_in.fouling, s_ann.fouling, d_i, d_o, k_wall)
        h_io = h_in * (d_i / d_o)
        tw = (h_io * t_in_m + h_ann * t_ann) / (h_io + h_ann)
        if u_prev and abs(u - u_prev) / u_prev < REL_TOL:
            break
        u_prev = u

    a_req = q / (u * dt_lm)
    a_prov = math.pi * d_o * length * n_par
    od = (a_prov - a_req) / a_req

    phi_in = mu_r_in ** (0.25 if re_in <= 2100 else 0.14)
    phi_ann = mu_r_ann ** (0.25 if re_ann_f <= 2100 else 0.14)
    dp_in = 4.0 * _f_kern_pipe(re_in) * (length / d_i) * (0.5 * f_in.rho * v_in**2) / phi_in
    # Kern Ch. 6 Eq. 6.13: 4 velocity heads per hairpin return bend in annulus
    dp_ann = (
        4.0 * _f_kern_annulus(re_ann_f, d_o, d_s) * (length / de_f) * (0.5 * f_ann.rho * v_ann**2) / phi_ann
        + n_series * 4.0 * (0.5 * f_ann.rho * v_ann**2)
    )

    if hot_in_annulus:
        v_h, v_c, dp_h, dp_c = v_ann, v_in, dp_ann, dp_in
    else:
        v_h, v_c, dp_h, dp_c = v_in, v_ann, dp_in, dp_ann

    tac = simple_tac(a_prov, m_h / fh.rho, dp_h, m_c / fc.rho, dp_c, cost_per_m2=900.0)

    reason = ""
    if not (0.5 <= v_h <= 3.0 and 0.5 <= v_c <= 3.0):
        reason = "velocity"
    elif dp_h > hot.allowed_dp or dp_c > cold.allowed_dp:
        reason = "dp"
    elif not (0.05 <= od <= 0.40):
        reason = "overdesign"

    return Result(
        "double_pipe",
        f"{pipe['label']} L={hairpin_len:.2f}m {n_series}s/{n_par}p",
        a_prov,
        u,
        dp_h,
        dp_c,
        tac,
        not reason,
        reason,
    )


def design(hot: Stream, cold: Stream) -> Result | None:
    pipes = load_pipes()
    # Standard market hairpin lengths: 12 ft (3.66 m), 16 ft (4.88 m), 20 ft (6.10 m)
    candidates = [
        evaluate(hot, cold, pipe, length, n_s, n_p)
        for pipe in pipes
        for length in (3.66, 4.88, 6.10)
        for n_s in (2, 4, 6, 8, 10)
        for n_p in (1, 2)
    ]
    return best_of(candidates)
