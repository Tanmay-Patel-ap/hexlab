from __future__ import annotations

import math
import sys

import advisor
from common import Fluid, Stream, cost_basis_label
from properties import coolprop_fluid


def demo_streams() -> tuple[Stream, Stream]:
    hot = Stream(
        Fluid(980, 4185, 0.00043, 0.655),
        t_in=80, t_out=50, m_dot=4.0, allowed_dp=7e4, fouling=0.00018, pressure=3e5, coolprop_name="Water",
    )
    cold = Stream(
        Fluid(994, 4178, 0.00072, 0.625),
        t_in=25, t_out=45, allowed_dp=7e4, fouling=0.00018, pressure=3e5, coolprop_name="Water",
    )
    return hot, cold


def _ask_number(
    prompt: str, default: float | None = None, optional: bool = False,
    min_value: float | None = None, exclusive_min: bool = False,
) -> float | None:
    suffix = " [blank to solve]" if optional else (f" [{default}]" if default is not None else "")
    while True:
        raw = input(f"{prompt}{suffix}: ").strip()
        if not raw:
            if optional:
                return None
            if default is not None:
                return default
        try:
            val = float(raw)
        except ValueError:
            print("  Enter a valid number.")
            continue
        if not math.isfinite(val):
            print("  Enter a finite number.")
            continue
        if min_value is not None and (val <= min_value if exclusive_min else val < min_value):
            op = ">" if exclusive_min else ">="
            print(f"  Value must be {op} {min_value}.")
            continue
        return val


def _ask_float(prompt: str, default: float, min_value: float | None = None, exclusive_min: bool = False) -> float:
    val = _ask_number(prompt, default=default, min_value=min_value, exclusive_min=exclusive_min)
    assert val is not None
    return val


def _ask_yes_no(prompt: str, default: bool = False) -> bool:
    raw = input(f"{prompt} {'[Y/n]' if default else '[y/N]'}: ").strip().lower()
    return default if not raw else raw.startswith("y")


def _prompt_stream(label: str, is_hot: bool) -> Stream:
    print(f"\n--- {label} Stream (SI units) ---")
    t_in = _ask_float("Inlet temperature (degC)", 80.0 if is_hot else 25.0)
    if is_hot:
        t_out: float | None = _ask_float("Outlet temperature (degC)", 50.0)
        m_dot: float | None = _ask_float("Mass flow rate (kg/s)", 4.0, min_value=0.0, exclusive_min=True)
    else:
        t_out = _ask_number("Outlet temperature (degC)", optional=True)
        m_dot = (
            _ask_float("Mass flow rate (kg/s)", 5.0, min_value=0.0, exclusive_min=True)
            if t_out is None
            else _ask_number("Mass flow rate (kg/s)", optional=True, min_value=0.0, exclusive_min=True)
        )
        if t_out is None and m_dot is None:
            t_out = _ask_float("Outlet temperature (degC)", 45.0)

    pressure = _ask_float("Operating pressure (bar)", 3.0, min_value=0.0, exclusive_min=True) * 1e5
    allowed_dp = _ask_float("Max allowed pressure drop (kPa)", 70.0, min_value=0.0, exclusive_min=True) * 1e3
    fouling = _ask_float("Fouling resistance (m2.K/W)", 0.00018, min_value=0.0)

    cp_name = input("CoolProp fluid name (or 'manual') [Water]: ").strip() or "Water"
    if cp_name.lower() == "manual":
        cp_name = ""

    fluid: Fluid | None = None
    if cp_name:
        try:
            fluid = coolprop_fluid(cp_name, 0.5 * (t_in + t_out) if t_out is not None else t_in, pressure)
        except (ValueError, RuntimeError):
            print(f"  '{cp_name}' not found or out of range in CoolProp - enter properties manually.")
            cp_name = ""
    if fluid is None:
        fluid = Fluid(
            rho=_ask_float("  Density rho (kg/m3)", 990.0, min_value=0.0, exclusive_min=True),
            cp=_ask_float("  Specific heat cp (J/kg.K)", 4180.0, min_value=0.0, exclusive_min=True),
            mu=_ask_float("  Viscosity mu (Pa.s)", 0.0006, min_value=0.0, exclusive_min=True),
            k=_ask_float("  Thermal conductivity k (W/m.K)", 0.62, min_value=0.0, exclusive_min=True),
        )

    return Stream(
        fluid=fluid, t_in=t_in, t_out=t_out, m_dot=m_dot, pressure=pressure, allowed_dp=allowed_dp,
        fouling=fouling, coolprop_name=cp_name or None,
        corrosive=_ask_yes_no("Corrosive?", False),
        dirty=_ask_yes_no("Dirty / heavy fouling?", False),
        particulates=_ask_yes_no("Contains particulates?", False),
    )


def main(argv: list[str] | None = None) -> None:
    args = sys.argv[1:] if argv is None else argv
    if "--demo" in args or _ask_yes_no("Use demo water-water duty?", default=True):
        hot, cold = demo_streams()
    else:
        hot, cold = _prompt_stream("Hot", is_hot=True), _prompt_stream("Cold", is_hot=False)

    rows, alloc_reasons, summary = advisor.compare(hot, cold)
    print(f"\nHX Design Studio v1.0 (Towler & Sinnott escalated to {cost_basis_label()}, multi-shell/pass)")
    print("Fluid allocation (Sinnott 12.7.1): " + "; ".join(alloc_reasons))
    print("-" * 92)
    print(f"{'Type':<13} {'Appl':<6} {'Area m2':<9} {'U W/m2K':<9} {'TAC $/yr':<10} {'Config / Notes'}")
    print("-" * 92)
    notes: list[str] = []
    for name, ok, reasons, res in rows:
        if res is None:
            print(f"{name:<13} {str(ok):<6} {'-':<9} {'-':<9} {'-':<10} {reasons[0]}")
        else:
            print(f"{name:<13} {str(ok):<6} {res.area_m2:<9.2f} {res.u_w_m2k:<9.1f} {res.tac_usd_yr:<10,.0f} {res.config}")
            notes.extend(f"[{name}] {w}" for w in res.warnings)
            notes.extend(f"[{name}] {r}" for r in reasons if r.startswith("Warning:"))
    print("-" * 92)
    print(summary)
    if notes:
        print("\nNotes & Warnings:")
        for note in notes:
            print(f"  - {note}")
    if sys.stdin.isatty() and "--demo" not in args and "--no-pause" not in args:
        input("\nPress Enter to exit...")


if __name__ == "__main__":
    main()
