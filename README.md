# HX Design Studio

A lightweight Python tool for preliminary thermal-hydraulic design and comparison of three heat exchanger types: **Double Pipe**, **Shell-and-Tube**, and **Plate-and-Frame**.

## Current Version (`v0.2`)
- Uses pure SI units internally (`°C`, `m`, `m²`, `kg/s`, `Pa`, `W`, `W/(m²·K)`, `Pa·s`) with `CoolProp` fluid property lookup and manual property fallback.
- **Double Pipe** follows Kern Ch. 6 with verified ASME B36.10 Sch 40 pipe data, `T_w` / `μ/μ_w` iteration, laminar/transition/turbulent correlations, and annulus pressure drop with return bends.
- **Shell-and-Tube** follows Sinnott Vol. 6 Ch. 12 using digitised `SS/TS jh & jf` curves, bundle clearance tables, and `triangular 1.25 2p` bundle constants.
- **Plate-and-Frame** includes the Kakaç & Liu thermal-hydraulic screening flow with placeholder geometry and constants.
- Compares feasible options across all three types using a simple placeholder TAC estimate.

## Run
```powershell
pip install -r requirements.txt
python run.py
```
