from __future__ import annotations

import math
from functools import lru_cache

from CoolProp.CoolProp import PropsSI

from common import Fluid, Stream


@lru_cache(maxsize=2048)
def coolprop_fluid(name: str, temp_c: float, pressure_pa: float) -> Fluid:
    if not math.isfinite(temp_c) or not math.isfinite(pressure_pa) or pressure_pa <= 0:
        raise ValueError("Temperature must be finite and pressure must be finite and positive.")
    t_k = temp_c + 273.15
    return Fluid(
        rho=float(PropsSI("D", "T", t_k, "P", pressure_pa, name)),
        cp=float(PropsSI("Cpmass", "T", t_k, "P", pressure_pa, name)),
        mu=float(PropsSI("V", "T", t_k, "P", pressure_pa, name)),
        k=float(PropsSI("L", "T", t_k, "P", pressure_pa, name)),
    )


@lru_cache(maxsize=2048)
def phase_code(name: str, temp_c: float, pressure_pa: float) -> int:
    return int(round(float(PropsSI("Phase", "T", temp_c + 273.15, "P", pressure_pa, name))))


def props_at(stream: Stream, temp_c: float) -> Fluid:
    if stream.coolprop_name:
        return coolprop_fluid(stream.coolprop_name, round(temp_c, 1), round(stream.pressure, -2))
    return stream.fluid
