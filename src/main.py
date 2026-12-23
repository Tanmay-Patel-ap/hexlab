"""Run fluid allocation, screening, sizing, and comparison across all three exchanger types."""

from __future__ import annotations

import advisor
from common import Fluid, Stream


def demo_streams() -> tuple[Stream, Stream]:
    hot = Stream(
        Fluid(980, 4185, 0.00043, 0.655),
        t_in=80, t_out=50, m_dot=4.0, allowed_dp=7e4, fouling=0.00018, pressure=3e5,
        coolprop_name="Water",
    )
    cold = Stream(
        Fluid(994, 4178, 0.00072, 0.625),
        t_in=25, t_out=45, allowed_dp=7e4, fouling=0.00018, pressure=3e5,
        coolprop_name="Water",
    )
    return hot, cold


def main() -> None:
    hot, cold = demo_streams()
    rows, alloc_reasons, summary = advisor.compare(hot, cold)

    print("HX Design Studio v0.4 (standard market sizes + selection advisor; placeholder TAC)")
    print("Fluid allocation (Sinnott 12.7.1): " + "; ".join(alloc_reasons))
    print("-" * 92)
    print(f"{'Type':<13} {'Appl':<6} {'Area m2':<9} {'U W/m2K':<9} {'TAC $/yr':<10} {'Config / Notes'}")
    print("-" * 92)
    for name, ok, reasons, res in rows:
        if res is None:
            print(f"{name:<13} {str(ok):<6} {'-':<9} {'-':<9} {'-':<10} {reasons[0]}")
        else:
            print(f"{name:<13} {str(ok):<6} {res.area_m2:<9.2f} {res.u_w_m2k:<9.1f} {res.tac_usd_yr:<10,.0f} {res.config}")
    print("-" * 92)
    print(summary)


if __name__ == "__main__":
    main()
