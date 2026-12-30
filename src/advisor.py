from __future__ import annotations

import double_pipe
import plate
import shell_tube
from common import Result, Stream, allocate_fluids, balance, cost_basis_label


def screen(hot: Stream, cold: Stream) -> list[tuple[str, bool, list[str]]]:
    try:
        _, _, th_out, _, tc_out = balance(hot, cold)
    except ValueError as exc:
        msg = str(exc)
        return [(name, False, [msg]) for name in ("double_pipe", "shell_tube", "plate")]

    approach = min(hot.t_in - tc_out, th_out - cold.t_in)
    if approach <= 0.0:
        msg = f"Temperature cross (approach {approach:.1f} K <= 0 K)."
        return [(name, False, [msg]) for name in ("double_pipe", "shell_tube", "plate")]

    st_ok = approach >= 5.0
    st_notes = (
        ["Versatile standard option across wide pressure, temperature, and fouling duties."]
        if st_ok
        else [f"Approach {approach:.1f} K < 5 K typical shell-and-tube limit."]
    )
    pl_ok, pl_reasons = plate.applicability_reasons(hot, cold)
    return [
        ("double_pipe", True, ["Good for small duties, high pressure, and pure counter-current flow (F = 1)."]),
        ("shell_tube", st_ok, st_notes),
        ("plate", pl_ok, pl_reasons),
    ]


def compare(hot: Stream, cold: Stream) -> tuple[list[tuple[str, bool, list[str], Result | None]], list[str], str]:
    designers = {"double_pipe": double_pipe.design, "shell_tube": shell_tube.design, "plate": plate.design}
    _, alloc_reasons = allocate_fluids(hot, cold)
    rows: list[tuple[str, bool, list[str], Result | None]] = []
    for name, ok, reasons in screen(hot, cold):
        best = designers[name](hot, cold) if ok else None
        merged = list(reasons) + (list(best.warnings) if best and best.warnings else [])
        rows.append((name, ok, merged, best))

    feasible = sorted([(name, res) for name, _, _, res in rows if res is not None], key=lambda pair: pair[1].tac_usd_yr)
    if not feasible:
        return rows, alloc_reasons, "No feasible design found across the three types under current constraints."

    win_name, win = feasible[0]
    summary = f"Lowest TAC ({cost_basis_label()}, +/-30%): {win_name} (${win.tac_usd_yr:,.0f}/yr)."
    if len(feasible) >= 2:
        ru_name, ru = feasible[1]
        gap = (ru.tac_usd_yr - win.tac_usd_yr) / max(win.tac_usd_yr, 1.0) * 100.0
        if gap <= 30.0:
            summary += f" {ru_name} is within {gap:.1f}% (inside +/-30% cost accuracy band)."
        if win_name == "double_pipe" and win.area_m2 > 20.0:
            summary += " Double-pipe area exceeds ~20 m2; consider shell-and-tube for compactness."
    return rows, alloc_reasons, summary
