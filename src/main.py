"""Run all three exchangers on a sample water-water duty."""

from __future__ import annotations

import double_pipe
import plate
import shell_tube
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
    print("HX Design Studio (real DP + S&T workbook tables; plate/cost placeholders)")
    print("-" * 72)
    print(f"{'Type':<13} {'Area m2':<9} {'U W/m2K':<9} {'TAC $/yr':<10} {'Config'}")
    print("-" * 72)

    results = []
    for mod in (double_pipe, shell_tube, plate):
        res = mod.design(hot, cold)
        name = mod.__name__
        if res is None:
            print(f"{name:<13} {'-':<9} {'-':<9} {'-':<10} no feasible match")
        else:
            results.append(res)
            print(f"{res.hx_type:<13} {res.area_m2:<9.2f} {res.u_w_m2k:<9.1f} {res.tac_usd_yr:<10,.0f} {res.config}")

    print("-" * 72)
    if results:
        win = min(results, key=lambda r: r.tac_usd_yr)
        print(f"Lowest TAC (placeholder): {win.hx_type} (${win.tac_usd_yr:,.0f}/yr)")


if __name__ == "__main__":
    main()
