# HX Design Studio

A lightweight Python tool for preliminary thermal-hydraulic design, fluid allocation, and comparison of three heat exchanger types: **Double Pipe**, **Shell-and-Tube**, and **Plate-and-Frame**.

## Current Version (`v0.4`)
- Uses pure SI units internally (`°C`, `m`, `m²`, `kg/s`, `Pa`, `W`, `W/(m²·K)`, `Pa·s`) with `CoolProp` fluid property lookup and manual property fallback.
- **Standard market dimensions:** ASME B36.10 Sch 40 pipe pairs & `12/16/20 ft` hairpins for Double Pipe; Sinnott Table 12.3 metric steel tubes (`16–50 mm`), preferred lengths (`1.83–7.32 m`), and all 10 Table 12.4 bundle constants (triangular & square, `1–8` passes) for Shell-and-Tube.
- **Fluid allocation & selection advisor:** applies Sinnott Vol. 6 §12.7.1 priority rules (corrosion, fouling, pressure, ΔP, temperature) to place streams on tube/shell side, screens all three types (pressure, temperature, particulates, close approach), and prints a ranked comparison with plain-English notes.
- **Double Pipe** follows Kern Ch. 6 with `T_w` / `μ/μ_w` iteration, laminar/transition/turbulent correlations, and annulus pressure drop with return bends.
- **Shell-and-Tube** follows Sinnott Vol. 6 Ch. 12 using digitised `SS/TS jh & jf` curves, bundle clearance tables, triangular/square pitch, and `T_w` / `μ/μ_w` iteration (validated against Sinnott `Ex. 19.1` & Sheet 2).
- **Plate-and-Frame** follows Kakaç & Liu Ch. 10 with `45°` chevron constants, `T_w` / `(μ/μ_w)^0.17` iteration, and channel + port pressure drop (validated against Kakaç & Liu `Ex. 10.1`).
- Compares feasible options across all three types using a simple placeholder TAC estimate.

## Run
```powershell
pip install -r requirements.txt
python run.py
```
