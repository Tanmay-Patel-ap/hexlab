"""Fluid property lookup using CoolProp, with manual Fluid fallback."""

from __future__ import annotations

from functools import lru_cache

from CoolProp.CoolProp import PropsSI

from common import Fluid, Stream


@lru_cache(maxsize=512)
def coolprop_fluid(name: str, temp_c: float, pressure_pa: float) -> Fluid:
    """Return SI Fluid properties from CoolProp at (T [degC], P [Pa])."""
    t_k = temp_c + 273.15
    rho = float(PropsSI("D", "T", t_k, "P", pressure_pa, name))
    cp = float(PropsSI("Cpmass", "T", t_k, "P", pressure_pa, name))
    mu = float(PropsSI("V", "T", t_k, "P", pressure_pa, name))
    k = float(PropsSI("L", "T", t_k, "P", pressure_pa, name))
    return Fluid(rho=rho, cp=cp, mu=mu, k=k)


def props_at(stream: Stream, temp_c: float) -> Fluid:
    """Look up properties via CoolProp when `coolprop_name` is set, else return manual `fluid`."""
    if stream.coolprop_name:
        return coolprop_fluid(stream.coolprop_name, round(temp_c, 2), round(stream.pressure, -2))
    return stream.fluid
