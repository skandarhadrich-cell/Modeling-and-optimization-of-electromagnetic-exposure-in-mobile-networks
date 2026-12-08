# ADS 2017 array validation — handoff to the Windows OpenCode agent

> **Status: completed on 6 December 2026.** The headless run was executed with
> `adsMomWrapper`; the results are in `results/ads/` and
> `results/csv/ads_array_results.csv`, and the evaluation is in
> `results/csv/m8_array_validation.csv`. Keep this file as the record of the
> protocol; do not re-run unless the report explicitly asks for a GUI or
> mesh-convergence pass.

**Read this whole file before touching ADS.** It is self-contained: the Windows
session has no access to the Linux conversation that produced it.

## 0. Role and stop condition

You are running on the Windows machine that has **Keysight ADS 2017** and its
license. Your only job is:

1. build the **three-element patch array** described below;
2. run the **EM simulation** in ADS 2017;
3. export the **raw data** (Touchstone and/or Data Display values) and the
   **screenshots**;
4. fill `results/csv/ads_array_results.csv` and `RUN_LOG.md`;
5. **stop.**

Do **not** edit `report/rapport.tex`, the Python models, the optimisation, or
any existing CSV. Do **not** invent, smooth, or "fix" a value. If something
cannot be measured, write `not_measured` and explain in `RUN_LOG.md`.

The Linux session will parse the exports, compute the active reflection
coefficients, write §7.6 of the report, and compile the PDF.

## 1. Project location and files to read first

Expected root on Windows:

```
C:\Work\RF_Exposure_Optimization
```

If the project is on a VMware share or elsewhere, **copy it to the local disk**
first (ADS and Windows file locking behave badly on shares). If the folder is
missing, stop and report the path you found.

Read, in this order:

| File | Why |
|---|---|
| `ads/OPENCODE_WINDOWS_HANDOFF.md` | this brief |
| `ads/array_design.py` | authoritative geometry, constants, criteria |
| `ads/ADS_RECIPE.md` | validated single-patch ADS 2017 workflow |
| `ads/ads_array_results_template.csv` | the CSV you must fill |
| `results/csv/ads_results.csv` | single-patch values, for context |

Do not modify `ads/array_design.py`. It is the source of truth for geometry.

## 2. Fixed inputs — do not change them

The three elements are the **validated single patch**, repeated. Only the
positions change.

| Parameter | Value |
|---|---|
| Frequency | 3.700 GHz |
| Patch length `L` | **21.16 mm** (ADS final; do not retune) |
| Patch width `W` | 26.54 mm |
| Inset depth `y` | 7.40 mm (not tuned) |
| Notch width | 2.28 mm |
| Feed width | 1.68 mm (50 Ω) |
| Gap each side of feed | 0.30 mm |
| Substrate height | **0.635 mm (25 mil)** |
| εr | 3.66 |
| tan δ | **read it in the material dialog and record it**; do not assume 0.0037 |
| Copper | 35 µm |
| Layer | `cond` |
| Ground | **infinite** in Momentum (do not draw a bottom ground polygon) |
| Board outline | 130 × 70 mm |
| Element spacing | **40.512 mm = λ/2** |
| Ports | 3 × TML 50 Ω, one per feed, at `y = 0` |

The substrate is a **generic dielectric** (`Dielectric_1 (3.66)`), *not* a
Rogers RO4350B laminate: 25 mil is not a standard RO4350B thickness. Keep the
name `Dielectric_1` and do not rename it to RO4350B.

### 2.1 Exact layout coordinates (mm)

Board: `x = 0..130`, `y = 0..70`. Patch bottom `y = 24.420`, patch top
`y = 45.580`, feed top `y = 31.820`.

| Element | Port | Patch x range | Notch x range | Feed x range |
|---|---|---|---|---|
| 1 (left) | P1 | 11.218 – 37.758 | 23.348 – 25.628 | 23.648 – 25.328 |
| 2 (centre) | P2 | 51.730 – 78.270 | 63.860 – 66.140 | 64.160 – 65.840 |
| 3 (right) | P3 | 92.242 – 118.782 | 104.372 – 106.652 | 104.672 – 106.352 |

Construction, identical to the validated single patch:

- each patch is **one polygon** with the notch cut out at the bottom edge;
- each feed is **one separate polygon** from `y = 0` to `y = 31.820`, width
  1.68 mm, centred on the patch;
- one **TML port** at `(x_centre, 0)`, width 1.68 mm, 50 Ω;
- port order **P1 left, P2 centre, P3 right**; the Touchstone row/column order
  must be P1, P2, P3.

## 3. Pre-flight (about 5 minutes, before drawing)

Record each answer in `RUN_LOG.md`.

1. **Layout technology.** Open/create the workspace, then set up the layout
   technology **first**. If not, ADS 2017 raises
   `Layout technology is not setup`.
2. **Substrate.** `Dielectric_1`, εr = 3.66, `h = 25 mil`, copper 0.035 mm,
   layer `cond`. Open the material definition and read `tanD`. Save a capture
   of the material dialog as `fig_ads_array_substrate_tand.png`. Do not change
   the value to match 0.0037.
3. **Far-field port weighting.** Open `Momentum Visualization → Far Fields`.
   Look for a per-port amplitude/phase table. Record `port_weighting = yes` or
   `no`. This decides whether the array gain is measured or estimated.
4. **Touchstone export.** Check whether ADS 2017 can export a 3-port `.s3p`
   (`File → Export`, Data File Tool, or Data Display export). Record the path
   you will use.
5. **ADS build.** Record the exact ADS version/build string.

## 4. Build and run

1. Create the workspace `array3_3p7GHz_wrk` (or similar).
2. Draw the board outline 130 × 70 mm (drawing convenience only).
3. Draw the three patches and three feeds using the coordinates above.
4. Place the three TML ports at `y = 0`.
5. EM setup: simulation menu **`EM`**, not `Momentum`.
6. Ports: **TML**, 50 Ω, reference impedance 50 Ω.
7. Sweep: **adaptive, 3.0–4.4 GHz**. If the full sweep is slow, a first quick
   3.6–3.8 GHz check is allowed; the final recorded run must be the full
   3.0–4.4 GHz adaptive sweep.
8. Run. Read S-parameters on the **adaptively fitted curve (AFS)**, not on the
   discrete frequency points.

If the mesh or convergence fails, adjust the mesh (not the geometry), record
what you changed, and re-run. Do not change `L`, `W`, `y`, the notch, or the
spacing to improve the match.

## 5. S-matrix and active S11 — the core deliverable

In a Data Display window, define the three complex active reflection
coefficients (equal excitation, 0° phase):

```
Sact1 = S(1,1) + S(1,2) + S(1,3)
Sact2 = S(2,2) + S(2,1) + S(2,3)
Sact3 = S(3,3) + S(3,1) + S(3,2)
VSWRact1 = (1 + abs(Sact1)) / (1 - abs(Sact1))
VSWRact2 = (1 + abs(Sact2)) / (1 - abs(Sact2))
VSWRact3 = (1 + abs(Sact3)) / (1 - abs(Sact3))
```

Do **not** compute active S11 by hand from dB readings. Let the Data Display
do the complex sum. Plot:

- `dB(Sact1)`, `dB(Sact2)`, `dB(Sact3)` versus frequency;
- `phase(Sact1)`, `phase(Sact2)`, `phase(Sact3)` versus frequency;
- the passive `S(1,1)`, `S(2,2)`, `S(3,3)`;
- the couplings `dB(S(2,1))`, `dB(S(3,1))`, `dB(S(3,2))`.

Put markers at:

- the minimum of each active curve, and
- 3.70 GHz.

Read, for each element:

- minimum active S11 (dB) and its frequency;
- active S11 at 3.70 GHz (dB and phase);
- active VSWR < 2 bandwidth;
- worst active S11 over **3.67–3.73 GHz** (the pre-registered band).

Read, at 3.70 GHz:

- passive `S11`, `S22`, `S33` (dB and phase);
- couplings `S21`, `S31`, `S32` (dB and phase).

Export the S-matrix to `results/ads/array_3p7GHz.s3p` if possible. The Linux
side can read RI, MA or DB format with 50 Ω reference. If export is impossible,
the Data Display values in the CSV are the fallback.

Captures:

- `fig_ads_array_smatrix.png` — passive and coupling curves;
- `fig_ads_array_active_s11.png` — the three active curves with the 3.67–3.73
  GHz band and the −10 dB line.

## 6. Far field

Open `Momentum Visualization → Far Fields → Antenna Parameters` at **3.70 GHz**.

### 6.1 If per-port weighting exists

Set all three ports to equal amplitude and **0° phase**. Record:

- directivity (dBi);
- gain (dBi);
- radiation efficiency (%);
- peak θ and φ;
- input power and radiated power;
- whether the reported gain is referred to **incident** or **accepted**
  power (read the panel label/documentation; record the answer).

Then take a 2D cut in the plane containing the array axis, **φ = 0°**, and read
the **HPBW of the array** there. Save:

- `fig_ads_array_pattern_3d.png`;
- `fig_ads_array_pattern_2d_phi0.png`;
- `fig_ads_array_antenna_params.png`.

### 6.2 If per-port weighting does not exist

Set `port_weighting = no` in the CSV. Do **not** report a single-port gain as
the array gain.

Measure two embedded patterns:

- **centre element**: drive P2, terminate P1 and P3 in 50 Ω;
- **edge element**: drive P1, terminate P2 and P3 in 50 Ω.

Save the φ = 0° cuts for both. Record their peak gain/directivity and HPBW.
The Linux side will estimate the array gain from these with a **±0.5–1 dB**
uncertainty and will label it as an estimate, not an ADS array result.

In both cases, do **not** use a far-field reading at 3 GHz: it is off resonance
and meaningless.

## 7. Pre-registered acceptance criteria — do not change

These were fixed before the run. Report `pass`, `fail`, or `estimated`; never
move a threshold to make a result pass.

| ID | Criterion | Threshold | Method |
|---|---|---|---|
| C1 | Array gain vs measured element | 9.47 ± 1.0 dBi | port-weighted far field |
| C2 | Array gain vs optimisation assumption | 9.77 ± 1.5 dBi | port-weighted far field |
| C3 | Active S11 of all 3 elements | ≤ −10 dB over 3.67–3.73 GHz | S-matrix |
| C4 | Mutual coupling | \|S21\|, \|S31\|, \|S32\| ≤ −15 dB at 3.70 GHz | S-matrix, indicative |
| C5 | HPBW in the array plane (φ = 0°) | 34° ± 6° | far field, indicative |
| C6 | Array directivity | 11.5 ± 1.0 dBi | far field, indicative |

Expected values, for orientation only (not targets to force):

- array factor: 4.77 dB;
- gain: 9.47 dBi from the measured 4.70 dBi element, or 9.77 dBi from the
  5 dBi optimisation assumption;
- directivity: about 11.46 dBi;
- HPBW: about 36.1° for the array factor alone, about 34° with a realistic
  element pattern;
- coupling: typically −15 to −20 dB, indicative only.

If C3 fails, that is a result: record the actual worst value and the actual
bandwidth. If C1/C2 fail, record the measured gain and the difference. Do not
retune the array to turn a fail into a pass.

## 8. File names and locations

Put the captures in `results/figures/ads/` and the data in `results/csv/`
(create `results/ads/` for the Touchstone file).

| File | Content |
|---|---|
| `results/figures/ads/fig_ads_array_layout.png` | layout with the 3 ports |
| `results/figures/ads/fig_ads_array_substrate_tand.png` | material dialog showing tan δ |
| `results/figures/ads/fig_ads_array_smatrix.png` | passive + coupling curves |
| `results/figures/ads/fig_ads_array_active_s11.png` | 3 active curves, band, −10 dB |
| `results/figures/ads/fig_ads_array_pattern_3d.png` | 3D pattern at 3.70 GHz |
| `results/figures/ads/fig_ads_array_pattern_2d_phi0.png` | φ = 0° cut |
| `results/figures/ads/fig_ads_array_antenna_params.png` | D, G, η, θ, φ, Pin, Prad |
| `results/ads/array_3p7GHz.s3p` | 3-port Touchstone, if available |
| `results/csv/ads_array_results.csv` | filled template |
| `RUN_LOG.md` | procedure, deviations, failures, criteria status |

PNG, no spaces in names. Keep the axes and legends readable; do not crop the
numbers out.

## 9. Fill `ads_array_results.csv`

Copy `ads/ads_array_results_template.csv` to `results/csv/ads_array_results.csv`
and fill it. Rules:

- `source` is one of `exported`, `datadisplay`, `manual`, `not_measured`;
- every unknown value is `not_measured`, never a guess;
- add a short note for every non-obvious value;
- if the `.s3p` exists, say `exported` for the S-parameters and still fill the
  minima/maxima from it or from Data Display.

## 10. `RUN_LOG.md` template

```markdown
# ADS 2017 array run log

- Date:
- Machine / Windows version:
- ADS version / build:
- Project path:
- Workspace path:

## Pre-flight
- Layout technology: ok / error
- Substrate tanD read: <value> (source: material dialog)
- Port weighting available: yes / no
- Touchstone export: available / not available (path:)
- Far-field gain reference: incident / accepted / unknown

## Run
- Sweep: adaptive 3.0–4.4 GHz
- Mesh changes:
- Warnings / errors:
- Runtime:

## Criteria
- C1: pass / fail / estimated -> value
- C2: pass / fail / estimated -> value
- C3: pass / fail -> worst value, frequency
- C4: pass / fail / indicative -> values
- C5: pass / fail / estimated -> value
- C6: pass / fail / indicative -> value

## Deviations and missing data
- ...

## Files written
- ...
```

## 11. Pitfalls specific to ADS 2017

- Set up the **layout technology first**, otherwise ADS refuses to open the
  layout.
- The EM menu is **`EM`**, not `Momentum`.
- The final S11 is read on the **AFS fitted curve**, not on discrete points.
- Momentum assumes an **infinite substrate and infinite ground** in this setup.
  The 130 × 70 mm outline is a drawing, not a finite ground. Gain is therefore
  optimistic (about 1 dB, an estimate, not a result).
- Do not use the 3 GHz far-field reading (8.6 % efficiency); it is off
  resonance.
- With three ports, the far field may be computed for one port at a time. Check
  the port weighting before claiming an array gain.
- If you export Touchstone, verify the port order is P1, P2, P3 and the
  reference impedance is 50 Ω.
- Windows paths: keep the workspace on the local disk; avoid long paths and
  spaces where possible.
- If you attempt AEL/command-line automation, first prove it on a read-only
  workspace check. `hpeesofsim` is the circuit simulator, not Momentum; use the
  EM Setup’s generated input files and the documented Momentum command-line
  flow, or stay in the GUI. Automation is optional; correctness is not.
- Never “improve” a result by changing geometry, thresholds, or a screenshot
  label.

## 12. Definition of done

- [ ] Three patches, three feeds, three TML ports, geometry as in §2.1.
- [ ] Adaptive 3.0–4.4 GHz run completed.
- [ ] 3×3 S-matrix read (or `.s3p` exported).
- [ ] Three active S11 curves computed **in Data Display**, not by hand.
- [ ] Active S11 at 3.70 GHz, minima and frequencies, worst value over
      3.67–3.73 GHz, and VSWR < 2 bandwidth recorded.
- [ ] Couplings S21, S31, S32 recorded.
- [ ] Far field at 3.70 GHz recorded; port weighting status stated.
- [ ] HPBW in the φ = 0° cut recorded (array if port weighting exists,
      embedded element otherwise).
- [ ] All PNGs and `ads_array_results.csv` saved with the names in §8.
- [ ] `RUN_LOG.md` filled, including failures and missing data.
- [ ] `report/rapport.tex` untouched.

### Minimum acceptable deliverable

If time or ADS blocks part of the work, the minimum is:

1. layout capture;
2. 3×3 S-matrix (or `.s3p`);
3. the three active S11 curves and the values in §5;
4. one far-field capture and the port-weighting status.

Everything missing must be `not_measured` in the CSV and listed in
`RUN_LOG.md`.

## 13. Hand-back message

When you stop, reply with:

```
DONE / PARTIAL / BLOCKED
Project: <path>
ADS: <version>
Files: <list>
C1..C6: <status and values>
Deviations: <list>
Missing: <list>
```

The Linux session will take it from there: parse the S-matrix, verify the
active S11, write §7.6, integrate the figures, and compile the report. Do not
edit the report yourself.
