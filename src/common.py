"""Core SI types and shared equations for HX Design Studio."""

from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class Fluid:
    rho: float  # kg/m3
    cp: float   # J/(kg.K)
    mu: float   # Pa.s
    k: float    # W/(m.K)


@dataclass(frozen=True)
class Stream:
    fluid: Fluid
    t_in: float                     # degC
    allowed_dp: float               # Pa
    m_dot: float | None = None      # kg/s
    t_out: float | None = None      # degC
    fouling: float = 0.0            # m2.K/W
    pressure: float = 1e5           # Pa
    coolprop_name: str | None = None
    corrosive: bool = False
    dirty: bool = False
    particulates: bool = False


@dataclass(frozen=True)
class Result:
    hx_type: str
    config: str
    area_m2: float
    u_w_m2k: float
    dp_hot_pa: float
    dp_cold_pa: float
    tac_usd_yr: float
    feasible: bool
    reason: str = ""


def _cp_mean(stream: Stream, t_other: float) -> float:
    if stream.coolprop_name:
        from properties import coolprop_fluid

        t_m = 0.5 * (stream.t_in + t_other)
        return coolprop_fluid(stream.coolprop_name, round(t_m, 2), round(stream.pressure, -2)).cp
    return stream.fluid.cp


def balance(hot: Stream, cold: Stream) -> tuple[float, float, float, float, float]:
    """Return (Q [W], m_hot, th_out, m_cold, tc_out)."""
    if hot.m_dot is not None and hot.t_out is not None:
        cp_h = _cp_mean(hot, hot.t_out)
        q = hot.m_dot * cp_h * (hot.t_in - hot.t_out)
        if q <= 0:
            raise ValueError("Hot stream must cool down.")
        if cold.m_dot is None and cold.t_out is not None:
            cp_c = _cp_mean(cold, cold.t_out)
            return q, hot.m_dot, hot.t_out, q / (cp_c * (cold.t_out - cold.t_in)), cold.t_out
        if cold.m_dot is not None and cold.t_out is None:
            cp_c = _cp_mean(cold, cold.t_in)
            tc_out = cold.t_in + q / (cold.m_dot * cp_c)
            if cold.coolprop_name:
                cp_c = _cp_mean(cold, tc_out)
                tc_out = cold.t_in + q / (cold.m_dot * cp_c)
            return q, hot.m_dot, hot.t_out, cold.m_dot, tc_out
    raise ValueError("Expected hot stream fully given and one unknown on cold.")


def lmtd(th_in: float, th_out: float, tc_in: float, tc_out: float) -> float:
    dt1, dt2 = th_in - tc_out, th_out - tc_in
    if dt1 <= 0 or dt2 <= 0:
        raise ValueError("Temperature cross.")
    if abs(dt1 - dt2) < 1e-6:
        return dt1
    return (dt1 - dt2) / math.log(dt1 / dt2)


def f_1shell(th_in: float, th_out: float, tc_in: float, tc_out: float) -> float:
    """1 shell pass, even tube pass LMTD correction factor (Sinnott Ch. 12)."""
    r = (th_in - th_out) / (tc_out - tc_in)
    p = (tc_out - tc_in) / (th_in - tc_in)
    if not (0 < p < 1):
        return 0.0
    if abs(r - 1.0) < 1e-6:
        w = 1 - p
        x, y = w / (1 - w), 1 / math.sqrt(2)
        if x <= y:
            return 0.0
        return (math.sqrt(2) * (1 - w) / w) / math.log((x + y) / (x - y))
    if 1 - p * r <= 0:
        return 0.0
    w = (1 - p * r) / (1 - p)
    s = math.sqrt(r * r + 1) / (r - 1)
    num, den = 1 + w - s + s * w, 1 + w + s - s * w
    if w <= 0 or num <= 0 or den <= 0:
        return 0.0
    f = s * math.log(w) / math.log(num / den)
    return f if 0 < f <= 1 else 0.0


def overall_u(
    h_in: float, h_out: float, rf_in: float, rf_out: float, d_in: float, d_out: float, k_wall: float = 45.0
) -> float:
    wall = d_out * math.log(d_out / d_in) / (2 * k_wall) if d_out > d_in else 0.0
    return 1.0 / (1 / h_out + rf_out + wall + (d_out / d_in) * (1 / h_in + rf_in))


def simple_tac(
    area_m2: float, vdot_h: float, dp_h: float, vdot_c: float, dp_c: float, cost_per_m2: float
) -> float:
    # Placeholder cost (replace with Towler & Sinnott + CEPCI in v0.5)
    annual_capex = 0.20 * cost_per_m2 * area_m2
    pump_kw = (vdot_h * dp_h + vdot_c * dp_c) / (0.70 * 1000)
    annual_opex = pump_kw * 8000 * 0.10
    return annual_capex + annual_opex


def best_of(results: list[Result]) -> Result | None:
    feasible = [r for r in results if r.feasible]
    return min(feasible, key=lambda r: r.tac_usd_yr) if feasible else None
