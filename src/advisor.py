"""Exchanger selection advisor: screen, allocate fluids, compare, and explain choice."""

from __future__ import annotations

import double_pipe
import plate
import shell_tube
from common import Result, Stream, balance


def screen(hot: Stream, cold: Stream) -> list[tuple[str, bool, list[str]]]:
    """Rule-based applicability screening across all three exchanger types."""
    _, _, th_out, _, tc_out = balance(hot, cold)
    max_p = max(hot.pressure, cold.pressure)
    max_t = max(hot.t_in, cold.t_in)
    approach = min(hot.t_in - tc_out, th_out - cold.t_in)

    out: list[tuple[str, bool, list[str]]] = []

    dp_notes = ["Good for small duties, high pressure, and pure counter-current flow (F = 1)."]
    out.append(("double_pipe", True, dp_notes))

    st_ok = approach >= 5.0
    st_notes = (
        ["Versatile standard option across wide pressure, temperature, and fouling duties."]
        if st_ok
        else [f"Approach {approach:.1f} K < 5 K typical shell-and-tube limit."]
    )
    out.append(("shell_tube", st_ok, st_notes))

    pl_reasons: list[str] = []
    pl_ok = True
    if max_p > 2.5e6:
        pl_ok = False
        pl_reasons.append(f"Pressure {max_p/1e5:.1f} bar > 25 bar gasket limit.")
    if max_t > 150.0:
        pl_ok = False
        pl_reasons.append(f"Temperature {max_t:.1f} C > 150 C gasket limit.")
    if hot.particulates or cold.particulates:
        pl_ok = False
        pl_reasons.append("Particulates block narrow plate channels.")
    if hot.dirty or cold.dirty:
        pl_reasons.append("Warning: dirty/fouling service increases plate maintenance.")
    if pl_ok and not pl_reasons:
        pl_reasons.append("Compact, high-U option suited to clean liquids and close approaches.")
    out.append(("plate", pl_ok, pl_reasons))
    return out


def compare(hot: Stream, cold: Stream) -> tuple[list[tuple[str, bool, list[str], Result | None]], list[str], str]:
    """Run fluid allocation, screening, and sizing across all three exchanger types."""
    designers = {
        "double_pipe": double_pipe.design,
        "shell_tube": shell_tube.design,
        "plate": plate.design,
    }
    _, alloc_reasons = shell_tube.allocate_fluids(hot, cold)

    rows: list[tuple[str, bool, list[str], Result | None]] = []
    for name, ok, reasons in screen(hot, cold):
        best = designers[name](hot, cold) if ok else None
        rows.append((name, ok, reasons, best))

    feasible = [(name, res) for name, _, _, res in rows if res is not None]
    feasible.sort(key=lambda pair: pair[1].tac_usd_yr)

    if not feasible:
        summary = "No feasible design found across the three types under current constraints."
        return rows, alloc_reasons, summary

    win_name, win = feasible[0]
    summary = f"Lowest placeholder TAC: {win_name} (${win.tac_usd_yr:,.0f}/yr)."
    if len(feasible) >= 2:
        ru_name, ru = feasible[1]
        gap = (ru.tac_usd_yr - win.tac_usd_yr) / max(win.tac_usd_yr, 1.0) * 100.0
        if gap <= 30.0:
            summary += f" {ru_name} is within {gap:.1f}% (inside +/-30% cost accuracy band)."
        if win_name == "double_pipe" and win.area_m2 > 20.0:
            summary += " Double-pipe area exceeds ~20 m2; consider shell-and-tube for compactness."
    return rows, alloc_reasons, summary
