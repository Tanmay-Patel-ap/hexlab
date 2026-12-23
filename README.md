# HX Design Studio (v0.1 Skeleton)

Minimal, procedure-first Python skeleton (zero external dependencies):

- `src/common.py` — SI types, energy balance, LMTD, `F` (1 shell), `U`, placeholder TAC
- `src/double_pipe.py` — Kern Ch. 6 flow
- `src/shell_tube.py` — Sinnott Ch. 12 flow
- `src/plate.py` — Kakaç & Liu flow
- `src/main.py` — runs all 3 and compares

Everything that belongs to later versions (real `data/*.json` tables, digitised `jh`/`jf` curves, wall-`T` / `mu/mu_w` iteration, `CoolProp`, CEPCI costing, diagnostics, UI/export) is stripped for now and marked with `# v0.2+` comments where it plugs back in.

## Run
```powershell
python run.py
```
(`run.py` checks Python, required files, and `requirements.txt`, then runs `src/main.py`.)
