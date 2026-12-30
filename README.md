# 🔥 HX Design Studio

Lightweight Python CLI for preliminary thermal-hydraulic design, fluid allocation, costing, and comparison of **Double Pipe**, **Shell-and-Tube**, and **Plate-and-Frame** heat exchangers in pure SI units.

---

## 🚀 Quick Start

1. **Install:** `pip install -r requirements.txt`
2. **Run:** `python run.py` (press `Enter` for the demo duty, or enter custom SI streams)
3. **Skip prompts:** `python run.py --demo`

---

## ✨ Key Features

* **🧭 Fluid Allocation & Advisor:** Applies Sinnott Vol. 6 §12.7.1 rules, screens all three types, ranks by TAC, and prints plain-English warnings.
* **🔁 Double Pipe:** Kern Ch. 6 with ASME B36.10 Sch 40 pairs (`2×1.25`–`4×3 in`), `12/16/20 ft` hairpins, series/parallel search, `T_w` / `μ/μ_w` iteration, and `K=4` return bends.
* **🛢️ Shell-and-Tube:** Sinnott Vol. 6 Ch. 12 with digitized `jh/jf` curves, Table 12.4 constants, `1.83–7.32 m` lengths, up to `1,000` tubes, and `1–6` shells in series (`F_t ≥ 0.75`).
* **🧊 Plate-and-Frame:** Kakaç & Liu Ch. 10 (`45°` chevron), integer-channel `1–2` pass search, channel + port `ΔP`, and `25 bar` / `150 °C` / particulate screening.
* **💰 Costing:** Towler & Sinnott (2008) Table 6.6 escalated via U.S. BLS PPI `PCU3324103324101` (Nov 2026, `2.3348×`), Hand factor `3.5`, CRF, and pumping opex (`~ ±30%`).
* **🛡️ Properties & Guards:** Cached `CoolProp` lookup with manual fallback, two-phase rejection, bidirectional energy balance, and temperature-cross handling.

---

## Technology Stack

* **Core:** Python 3.11+, stdlib (`dataclasses`, `lru_cache`, `json`, `math`, `unittest`)
* **Properties:** `CoolProp` (manual fallback)
* **Data:** JSON tables in `data/` (ASME pipes, Sinnott curves, Kakaç plate, Towler + BLS PPI costs)

---

## Usage

```powershell
python run.py              # interactive mode (Enter runs demo)
python run.py --demo       # water-water demo without prompts
python run.py --no-pause   # skip exit prompt
```

Switch the active escalation index in [data/cost_tables.json](data/cost_tables.json) under `"escalation.active"`:
* `"ppi_hx"` *(default)* — `PCU3324103324101` (`2006-01 = 275.0` → `2026-11 = 642.068`, `2.3348×`)
* `"ppi_machinery"` — `WPU11` (`2006-01 = 124.0` → `2026-11 = 208.59`, `1.6822×`)

---

## Validation

| Case | Metric | Error |
|---|---|---:|
| Sinnott `Ex. 19.1` | `U_o` / Area | `+0.63%` / `+0.01%` |
| Excel Sheet 2 | `U_o` / `ΔP_t` / `ΔP_s` | `-0.20%` / `-0.43%` / `+0.28%` |
| Kakaç & Liu `Ex. 10.1` | `U_f` / `ΔP_h` / `ΔP_c` | `-0.02%` / `-0.08%` / `+0.31%` |
| Towler `Ex. 6.2` (Jan 2006) | Purchased cost | `0.000%` |
| LMTD / `F_t` (1–6 shells) | Max abs error | `6.968e-6 K` / `1.593e-5` |

*Cost caveat: `±30%` accuracy, static `$0.10/kWh` electricity, and CS (DP/S&T) vs. 304SS (Plate) in Table 6.6.*

---

## 🔮 Future Enhancements

* `30°/60°` plate angles, multi-pass `F_t`, and vendor plate catalogs
* `30/38/50 mm` S&T tube ODs, baffle-cut interpolation, nozzle `ΔP`, and Bell-Delaware correction
* Alloy material multipliers and live electricity pricing
* Streamlit UI and `.xlsx` datasheet export

---

## Author

*Built with ❤️ by* **Aditya**
