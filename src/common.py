from __future__ import annotations

import json
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

COST_FILE = Path(__file__).resolve().parents[1] / "data" / "cost_tables.json"
BALANCE_REL_TOL = 0.02
CP_ITER_MAX = 10
CP_TEMP_TOL_C = 1e-4


@dataclass(frozen=True)
class Fluid:
    rho: float
    cp: float
    mu: float
    k: float


@dataclass(frozen=True)
class Stream:
    fluid: Fluid
    t_in: float
    allowed_dp: float
    m_dot: float | None = None
    t_out: float | None = None
    fouling: float = 0.0
    pressure: float = 1e5
    coolprop_name: str | None = None
    corrosive: bool = False
    dirty: bool = False
    particulates: bool = False


@dataclass(frozen=True)
class Duty:
    q: float
    m_h: float
    th_out: float
    m_c: float
    tc_out: float
    dt_lm: float
    th_m: float
    tc_m: float
    fh: Fluid
    fc: Fluid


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
    warnings: tuple[str, ...] = ()


@lru_cache(maxsize=1)
def load_cost_tables() -> dict:
    return json.loads(COST_FILE.read_text(encoding="utf-8"))


def allocate_fluids(hot: Stream, cold: Stream) -> tuple[bool, list[str]]:
    rules = (
        (hot.corrosive, cold.corrosive, "more corrosive stream (reduces alloy shell/outer cost)."),
        (hot.dirty, cold.dirty, "higher fouling tendency (easier cleaning & velocity control)."),
        (hot.particulates, cold.particulates, "particulates present (avoids baffle dead zones & simplifies cleaning)."),
        (hot.fouling > cold.fouling * 1.2, cold.fouling > hot.fouling * 1.2, "higher fouling resistance."),
        (hot.pressure > cold.pressure * 1.2, cold.pressure > hot.pressure * 1.2, "higher operating pressure (cheaper than thick shell)."),
        (hot.allowed_dp < cold.allowed_dp * 0.8, cold.allowed_dp < hot.allowed_dp * 0.8, "tighter allowed pressure drop."),
    )
    for h_flag, c_flag, msg in rules:
        if h_flag and not c_flag:
            return True, [f"Hot inside: {msg}"]
        if c_flag and not h_flag:
            return False, [f"Cold inside: {msg}"]
    if hot.t_in >= cold.t_in:
        return True, ["Hot inside: hotter stream lowers outer surface temperature / heat loss."]
    return False, ["Cold inside: default allocation."]


def _validate_stream(stream: Stream, label: str) -> None:
    if not math.isfinite(stream.t_in):
        raise ValueError(f"{label} inlet temperature must be finite.")
    if stream.t_out is not None and not math.isfinite(stream.t_out):
        raise ValueError(f"{label} outlet temperature must be finite.")
    if stream.m_dot is not None and (not math.isfinite(stream.m_dot) or stream.m_dot <= 0):
        raise ValueError(f"{label} mass flow rate must be finite and positive.")
    if not math.isfinite(stream.allowed_dp) or stream.allowed_dp <= 0:
        raise ValueError(f"{label} allowed pressure drop must be finite and positive.")
    if not math.isfinite(stream.pressure) or stream.pressure <= 0:
        raise ValueError(f"{label} operating pressure must be finite and positive.")
    if not math.isfinite(stream.fouling) or stream.fouling < 0:
        raise ValueError(f"{label} fouling resistance must be finite and non-negative.")


def _check_liquid_phase(stream: Stream, temp_c: float, label: str) -> None:
    if not stream.coolprop_name:
        return
    from properties import phase_code

    if phase_code(stream.coolprop_name, round(temp_c, 1), round(stream.pressure, -2)) == 6:
        raise ValueError(f"{label} stream '{stream.coolprop_name}' is two-phase at {temp_c:.1f} C, {stream.pressure/1e5:.2f} bar.")


def _cp_mean(stream: Stream, t_other: float) -> float:
    if stream.coolprop_name:
        from properties import coolprop_fluid

        return coolprop_fluid(stream.coolprop_name, round(0.5 * (stream.t_in + t_other), 1), round(stream.pressure, -2)).cp
    if not math.isfinite(stream.fluid.cp) or stream.fluid.cp <= 0:
        raise ValueError("Fluid specific heat cp must be finite and positive.")
    return stream.fluid.cp


def _check_direction(stream: Stream, t_out: float, is_hot: bool) -> None:
    if is_hot and t_out >= stream.t_in:
        raise ValueError("Hot stream must cool down.")
    if not is_hot and t_out <= stream.t_in:
        raise ValueError("Cold stream must warm up.")


def _solve_other(known: Stream, other: Stream, known_is_hot: bool) -> tuple[float, float, float]:
    k_label, o_label = ("Hot", "Cold") if known_is_hot else ("Cold", "Hot")
    sign = 1.0 if known_is_hot else -1.0
    assert known.m_dot is not None and known.t_out is not None
    _check_direction(known, known.t_out, known_is_hot)
    _check_liquid_phase(known, known.t_in, k_label)
    _check_liquid_phase(known, known.t_out, k_label)
    dt_known = (known.t_in - known.t_out) if known_is_hot else (known.t_out - known.t_in)
    q = known.m_dot * _cp_mean(known, known.t_out) * dt_known

    if other.m_dot is None and other.t_out is not None:
        _check_direction(other, other.t_out, not known_is_hot)
        _check_liquid_phase(other, other.t_in, o_label)
        _check_liquid_phase(other, other.t_out, o_label)
        dt_other = (other.t_out - other.t_in) if known_is_hot else (other.t_in - other.t_out)
        return q, q / (_cp_mean(other, other.t_out) * dt_other), other.t_out

    if other.m_dot is not None and other.t_out is None:
        _check_liquid_phase(other, other.t_in, o_label)
        t_out = other.t_in + sign * q / (other.m_dot * _cp_mean(other, other.t_in))
        if other.coolprop_name:
            for _ in range(CP_ITER_MAX):
                t_next = other.t_in + sign * q / (other.m_dot * _cp_mean(other, t_out))
                if abs(t_next - t_out) < CP_TEMP_TOL_C:
                    t_out = t_next
                    break
                t_out = t_next
        _check_liquid_phase(other, t_out, o_label)
        return q, other.m_dot, t_out

    if other.m_dot is not None and other.t_out is not None:
        _check_direction(other, other.t_out, not known_is_hot)
        _check_liquid_phase(other, other.t_in, o_label)
        _check_liquid_phase(other, other.t_out, o_label)
        dt_other = (other.t_out - other.t_in) if known_is_hot else (other.t_in - other.t_out)
        q_other = other.m_dot * _cp_mean(other, other.t_out) * dt_other
        if abs(q - q_other) / max(q, q_other, 1e-12) > BALANCE_REL_TOL:
            raise ValueError(f"Over-specified duty does not close energy balance (Q_hot={q:.1f} W vs Q_cold={q_other:.1f} W).")
        return q, other.m_dot, other.t_out

    raise ValueError("Expected one stream fully given and one unknown on the other stream.")


def balance(hot: Stream, cold: Stream) -> tuple[float, float, float, float, float]:
    _validate_stream(hot, "Hot")
    _validate_stream(cold, "Cold")
    if hot.m_dot is not None and hot.t_out is not None:
        q, m_c, tc_out = _solve_other(hot, cold, known_is_hot=True)
        return q, hot.m_dot, hot.t_out, m_c, tc_out
    if cold.m_dot is not None and cold.t_out is not None:
        q, m_h, th_out = _solve_other(cold, hot, known_is_hot=False)
        return q, m_h, th_out, cold.m_dot, cold.t_out
    raise ValueError("Expected one stream fully given and one unknown on the other stream.")


def prepare_duty(hot: Stream, cold: Stream) -> Duty:
    from properties import props_at

    q, m_h, th_out, m_c, tc_out = balance(hot, cold)
    dt_lm = lmtd(hot.t_in, th_out, cold.t_in, tc_out)
    th_m = 0.5 * (hot.t_in + th_out)
    tc_m = 0.5 * (cold.t_in + tc_out)
    return Duty(q, m_h, th_out, m_c, tc_out, dt_lm, th_m, tc_m, props_at(hot, th_m), props_at(cold, tc_m))


def lmtd(th_in: float, th_out: float, tc_in: float, tc_out: float) -> float:
    if not all(math.isfinite(v) for v in (th_in, th_out, tc_in, tc_out)):
        raise ValueError("Temperatures must be finite.")
    dt1, dt2 = th_in - tc_out, th_out - tc_in
    if dt1 <= 0 or dt2 <= 0:
        raise ValueError("Temperature cross.")
    return dt1 if abs(dt1 - dt2) < 1e-6 else (dt1 - dt2) / math.log(dt1 / dt2)


def f_factor(th_in: float, th_out: float, tc_in: float, tc_out: float, n_shells: int = 1) -> float:
    if not all(math.isfinite(v) for v in (th_in, th_out, tc_in, tc_out)):
        return 0.0
    if th_in <= tc_in or tc_out <= tc_in or th_out >= th_in or n_shells < 1:
        return 0.0
    r = (th_in - th_out) / (tc_out - tc_in)
    p = (tc_out - tc_in) / (th_in - tc_in)
    if not (0 < p < 1):
        return 0.0
    if abs(r - 1.0) < 1e-6:
        denom = n_shells - n_shells * p + p
        if denom <= 0:
            return 0.0
        w = (n_shells - n_shells * p) / denom
        x, y = w / (1 - w), 1 / math.sqrt(2)
        if not (0 < w < 1) or x <= y:
            return 0.0
        f = (math.sqrt(2) * (1 - w) / w) / math.log((x + y) / (x - y))
        return f if 0 < f <= 1 else 0.0
    if 1 - p * r <= 0:
        return 0.0
    w = ((1 - p * r) / (1 - p)) ** (1.0 / n_shells)
    s = math.sqrt(r * r + 1) / (r - 1)
    num, den = 1 + w - s + s * w, 1 + w + s - s * w
    if w <= 0 or num <= 0 or den <= 0:
        return 0.0
    f = s * math.log(w) / math.log(num / den)
    return f if 0 < f <= 1 else 0.0


def f_1shell(th_in: float, th_out: float, tc_in: float, tc_out: float) -> float:
    return f_factor(th_in, th_out, tc_in, tc_out, n_shells=1)


def overall_u(
    h_in: float, h_out: float, rf_in: float, rf_out: float, d_in: float, d_out: float, k_wall: float = 45.0
) -> float:
    if h_in <= 0 or h_out <= 0 or d_in <= 0 or d_out <= 0 or k_wall <= 0:
        raise ValueError("Heat transfer coefficients, diameters, and k_wall must be positive.")
    if rf_in < 0 or rf_out < 0:
        raise ValueError("Fouling resistances must be non-negative.")
    wall = d_out * math.log(d_out / d_in) / (2 * k_wall) if d_out > d_in else 0.0
    return 1.0 / (1 / h_out + rf_out + wall + (d_out / d_in) * (1 / h_in + rf_in))


def crf(rate: float, years: int) -> float:
    if years <= 0:
        raise ValueError("Life years must be positive.")
    if rate == 0:
        return 1.0 / years
    k = (1 + rate) ** years
    return rate * k / (k - 1)


def cost_warnings(cost_key: str, area_m2: float, tables: dict | None = None, n_units: int = 1) -> tuple[str, ...]:
    c = (tables or load_cost_tables())["exchangers"][cost_key]
    unit_area = area_m2 / max(n_units, 1)
    s_min, s_max = float(c["s_min"]), float(c["s_max"])
    if unit_area < s_min or unit_area > s_max:
        return (f"Cost extrapolated: {cost_key} area {unit_area:.2f} m2/unit outside Table 6.6 range [{s_min:.0f}, {s_max:.0f}] m2.",)
    return ()


def cost_index_factor(tables: dict | None = None) -> float:
    tables = tables or load_cost_tables()
    esc = tables.get("escalation")
    if esc and esc.get("active") in esc:
        idx = esc[esc["active"]]
        return float(idx["current"]) / float(idx["base"])
    return float(tables["cepci_current"]) / float(tables["cepci_base"])


def cost_basis_label(tables: dict | None = None) -> str:
    tables = tables or load_cost_tables()
    esc = tables.get("escalation")
    if esc and esc.get("active") in esc:
        idx = esc[esc["active"]]
        return f"BLS PPI {idx['series']} {idx['current_date']}"
    return f"2006 USGC CEPCI={tables['cepci_current']}"


def purchase_cost(cost_key: str, area_m2: float, tables: dict | None = None, base_2006: bool = False) -> float:
    tables = tables or load_cost_tables()
    c = tables["exchangers"][cost_key]
    ce_base = float(c["a"]) + float(c["b"]) * (max(area_m2, 0.01) ** float(c["n"]))
    return ce_base if base_2006 else ce_base * cost_index_factor(tables)


def estimate_tac(
    cost_key: str, area_m2: float, vdot_h: float, dp_h: float, vdot_c: float, dp_c: float, n_units: int = 1
) -> float:
    tables = load_cost_tables()
    econ = tables["economics"]
    installed = n_units * purchase_cost(cost_key, area_m2 / n_units, tables) * float(tables["hand_install_factor"])
    annual_capex = crf(float(econ["interest_rate"]), int(econ["life_years"])) * installed
    pump_kw = (vdot_h * dp_h + vdot_c * dp_c) / (float(econ["pump_efficiency"]) * 1000.0)
    return annual_capex + pump_kw * float(econ["hours_per_year"]) * float(econ["electricity_usd_kwh"])


def best_of(results: list[Result]) -> Result | None:
    feasible = [r for r in results if r.feasible]
    return min(feasible, key=lambda r: r.tac_usd_yr) if feasible else None
