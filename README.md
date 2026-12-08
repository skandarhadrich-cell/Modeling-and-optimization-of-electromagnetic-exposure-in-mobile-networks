<div align="center">

# Modelling and Optimization of Electromagnetic Exposure in Mobile Networks

**Decision-support tool for 5G/6G radio-frequency exposure at 3.7 GHz**

From propagation and a 3-element array to SAR, thermal and link budgets — then optimisation, with an ADS-2017 antenna validation.

![Python](https://img.shields.io/badge/Python-3.14-3776AB?logo=python&logoColor=white)
![Tests](https://img.shields.io/badge/tests-40%20passed-2ea44f)
![Report](https://img.shields.io/badge/report-34%20pages%20·%20French-8A2BFF)
![ADS](https://img.shields.io/badge/ADS-2017%20Momentum-orange)

</div>

---

## Overview

How much power can a 3.7 GHz base station radiate while keeping human exposure acceptable **and** the link above 100 Mbit/s? This project answers that question with a fully traceable Python chain and reports where the model, and the antenna, actually stand.

The pipeline couples:

- free-space propagation and a 3-element uniform linear array;
- an exact 1-D multilayer head solver (skin, fat, bone, CSF, brain);
- specific absorption rate (SAR), Pennes bioheat and membrane potential;
- SINR, throughput, energy and cost;
- PSO / genetic algorithm / brute-force optimisation with constraints;
- an ADS 2017 Momentum validation of the antenna (RF only).

```
P_t, N, θ, φ
      │
      ▼
 propagation ──► ULA ──► layered head ──► SAR ──► Pennes ──► ΔT
      │                                    │
      └────────────► SINR ──► R_b ─────────┴──► membrane ΔV_m
                                │
                                ▼
                  objective J + constraints
                                │
                     PSO / GA / brute-force scan
                                │
                                ▼
                   N*, P_t*, EIRP, Pareto front
```

## Headline results

### Phase 1 — power/exposure optimisation (default `G_el = 5 dBi`)

| Quantity | Result |
|---|---|
| Optimal number of elements | **N\* = 3** |
| Optimal transmit power | **P_t\* = 8.98 W** |
| EIRP | **85.2 W** |
| Throughput | **141.7 Mbit/s** (42 % above the 100 Mbit/s requirement) |
| Peak SAR | **0.135 × reference** (86.5 % reduction) |
| Temperature rise | 0.135 × reference |
| Objective | J\* = −0.2535 (reference J = −0.03) |

The optimum is **interior**, not on the QoS floor: the rate weight trades some exposure for throughput. PSO and GA agree with a brute-force scan. `N*` is not a universal constant — the 5×5 weight map spans `N* = 1…16` (see `results/figures/python/fig11_sensitivity_n.png`).

Using the **measured** array element gain (3.56 dBi instead of 5 dBi) keeps `N* = 3` and moves the optimum to `P_t = 10.66 W`, EIRP = 72.6 W (`results/csv/m6_gain_sensitivity.csv`).

### Phase 2 — ADS 2017 three-element array validation

| Criterion | Measured | Pre-registered target | Status |
|---|---|---|---|
| C1 gain, accepted power | 8.50 dBi | 9.47 ± 1.0 dBi | **marginal pass** (+0.03 dB) |
| C1 gain, incident power | 8.33 dBi | 9.47 ± 1.0 dBi | **fail** (−0.14 dB) |
| C2 gain, array vs element | 8.50 dBi | 9.77 ± 1.5 dBi | pass (low margin) |
| C3 active `S11`, worst in band | −5.53 dB @ 3.670 GHz | ≤ −10 dB | **fail** |
| C4 coupling | −18.91 dB | ≤ −15 dB | pass |
| C5 half-power beamwidth | 32.24° | 34° ± 6° | pass |
| C6 directivity | 10.06 dBi | 11.46 ± 1.0 dBi | **fail** |

The array is about **1 dB below the ideal `G_el·N`**, so that assumption is not robustly confirmed. The C3 failure is dominated by the 60 MHz window being wider than the 33.66 MHz passive element band; the real coupling signature is the centre element degrading from −22.98 dB to −11.18 dB at 3.70 GHz. Thresholds were **not** changed after the run.

<div align="center">
<table>
<tr>
<td width="50%"><img src="results/figures/python/fig03_sar_distribution.png" alt="SAR distribution in the layered head"><br><sub><b>SAR in the 5-layer head model</b> (Python solver).</sub></td>
<td width="50%"><img src="results/figures/python/fig10_pareto.png" alt="Exposure–throughput Pareto front"><br><sub><b>Exposure–throughput Pareto front</b> — minimum SAR for any required rate.</sub></td>
</tr>
</table>
</div>

## Repository layout

```
config/          physical constants, scenarios, weights, tissue materials
models/          propagation, antenna_array, head_model, sar, thermal,
                 membrane, communication, energy_cost
optimization/    objective, constraints, pso, genetic_algorithm
experiments/     baseline (M1), bio_comm (M2), optimize (M3),
                 sensitivity (M4), gain_sensitivity
ads/             design.py (patch), array_design.py (geometry + criteria),
                 array_validation.py (C1–C6), ADS_RECIPE.md, handoff brief
validation/      40 pytest tests (M1–M3, array design and exports)
report/          rapport.tex + rapport.pdf (French final report, 34 pages)
results/         figures/python, figures/ads, csv, ads (exports + run log)
main.py          command-line entry point
```

## Quick start

```bash
git clone https://github.com/skandarhadrich-cell/Modeling-and-optimization-of-electromagnetic-exposure-in-mobile-networks.git
cd Modeling-and-optimization-of-electromagnetic-exposure-in-mobile-networks

python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

| Command | What it produces |
|---|---|
| `python main.py baseline` | M1 reference scenario, field/SAR/thermal profiles, figures 1–4 |
| `python main.py bio` | M2 Pennes, membrane, SINR/rate, energy and cost |
| `python main.py optimize` | M3 PSO/GA, before/after, Pareto front |
| `python main.py sensitivity` | M4 weight sensitivity maps |
| `python main.py gain` | Element-gain sweep (4.70 / 4.00 / 3.56 / 3.00 dBi) |
| `python main.py ads` | M5 inset-fed patch design for ADS |
| `python main.py array` | M7 array geometry + M8 C1–C6 evaluation |

Everything is written to `results/` (CSV tables and PNG figures). The commands are deterministic and need no ADS licence; ADS is only used to produce the validation exports already stored in `results/ads/`.

## Report

The final report is **French**, 34 pages, with a French-only “Résumé” and the bibliography last:

**[`report/rapport.pdf`](report/rapport.pdf)** · source: [`report/rapport.tex`](report/rapport.tex)

Rebuild it with:

```bash
cd report
pdflatex rapport.tex
pdflatex rapport.tex
```

## ADS validation — scope and honesty

- **Scope.** ADS 2017 Momentum validates the **RF antenna only** (S-parameters, gain, pattern). It does **not** validate SAR, temperature or the link budget; those come from the Python chain.
- **Single patch.** Designed with `ads/design.py`, simulated in the ADS GUI; figures 14–20 of the report are genuine captures (`results/figures/ads/fig_ads_*.png`).
- **Three-element array.** Run headless on 6 December 2026 (`adsMomWrapper`, MomEngine 12.60.405). There are **no GUI screenshots**: every array figure is a reconstruction from the exported data, and is labelled as such — never presented as a capture. See [`results/ads/RUN_LOG.md`](results/ads/RUN_LOG.md).
- **Disclosed limitations.** Default mesh (891 unknowns), infinite substrate and ground, no mesh-convergence study, and a generic εr = 3.66 dielectric at h = 0.635 mm (not a RO4350B laminate). These are recorded in [`ASSUMPTIONS.md`](ASSUMPTIONS.md) (A9, A11, A17) and report §7.6.

<div align="center">
<img src="results/figures/ads/fig_ads_array_pattern_2d_phi0.png" width="62%" alt="Array radiation pattern, φ = 0° cut">
<br><sub><b>Array pattern, φ = 0° cut</b> — reconstruction from the ADS exports (not a screenshot).</sub>
</div>

## Key modelling assumptions

The full register is in [`ASSUMPTIONS.md`](ASSUMPTIONS.md). Two decisions shape every result:

1. **Fixed absolute interference.** `P_I` is frozen at its `X_ref` value (SIR = 30 dB), so `R_b` genuinely depends on the decision variables. A fixed SIR ratio would make the problem degenerate.
2. **Co-located far-field geometry.** `S/P_r = 4π/λ²`, so array gain cannot reduce head SAR; only EIRP reduction can. Phase 1 therefore reports an honest *power-floor* result, not a beamforming result.

## Tests

```bash
python -m pytest validation -q
# 40 passed
```

The tests cover the multilayer solver, SAR/thermal chain, membrane model, PSO/GA consistency, the array geometry and the Touchstone export/criteria evaluation.

## Data and provenance

- `results/csv/m8_array_validation.csv` — authoritative C1–C6 evaluation.
- `results/ads/array_3p7GHz.s3p` — standard 3-port Touchstone export (row-major).
- `results/ads/array3_3p7GHz_wrk/` — raw ADS exports (`array3.citi`, `proj.ant`, `proj.fff`, `proj.ltd`) and run log.
- `results/csv/m1_*` … `m6_*` — Python results backing the report tables.

---

<div align="center">
<sub>Skandar Hadrich &amp; Med Amine Jileni · ENIT, Université de Tunis El Manar · 2026–2027<br>
Supervisor: Taoufik Aguili</sub>
</div>
