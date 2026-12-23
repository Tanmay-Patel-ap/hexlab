# HX Design Studio

A lightweight Python tool for preliminary thermal-hydraulic design and comparison of three heat exchanger types: **Double Pipe**, **Shell-and-Tube**, and **Plate-and-Frame**.

## Current Version (`v0.3`)
- Uses pure SI units internally (`°C`, `m`, `m²`, `kg/s`, `Pa`, `W`, `W/(m²·K)`, `Pa·s`) with `CoolProp` fluid property lookup and manual property fallback.
- **Double Pipe** follows Kern Ch. 6 with verified ASME B36.10 Sch 40 pipe data, `T_w` / `μ/μ_w` iteration, laminar/transition/turbulent correlations, and annulus pressure drop with return bends.
- **Shell-and-Tube** follows Sinnott Vol. 6 Ch. 12 using digitised `SS/TS jh & jf` curves, bundle clearance tables, `triangular 1.25 2p` bundle constants, configurable `hot_in_tubes`, and `T_w` / `μ/μ_w` iteration (validated against Sinnott `Ex. 19.1` & Sheet 2).
- **Plate-and-Frame** follows Kakaç & Liu Ch. 10 with `45°` chevron constants, `T_w` / `(μ/μ_w)^0.17` iteration, and channel + port pressure drop (validated against Kakaç & Liu `Ex. 10.1`).
- Compares feasible options across all three types using a simple placeholder TAC estimate.

## Run
```powershell
pip install -r requirements.txt
python run.py
```
