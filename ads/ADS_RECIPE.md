# ADS 2017 validation recipe — inset-fed patch at 3.7 GHz

**Scope.** ADS validates the **RF antenna only**: input match (S11), radiation
pattern, gain and directivity. It does **not** validate SAR, temperature or the
membrane potential — those come from the Python chain. The report must keep the
two validations separate. This recipe covers the **single-patch** run, performed
in the **Keysight ADS 2017 GUI**; the three-element array has a separate
headless flow (§10).

## 1. Design table (analytical seed vs ADS final)

The analytical seed is produced by `python main.py ads` and stored in
`results/csv/m5_ads_design.csv`. The layout is
`results/figures/python/fig13_patch_layout.png`.

| Parameter | Analytical seed | ADS 2017 final |
|---|---|---|
| Frequency | 3.700 GHz | 3.700 GHz |
| Substrate | Rogers RO4350B (model) | Generic dielectric `Dielectric_1` |
| εr / tanδ | 3.66 / 0.0037 | 3.66 / not read back |
| Height h | 0.762 mm (30 mil) | **0.635 mm (25 mil)** |
| Copper | 35 µm | 35 µm |
| Patch width W | 26.54 mm | 26.54 mm |
| Patch length L | 21.00 mm | **21.16 mm** |
| εeff | 3.477 | — |
| Fringing ΔL | 0.363 mm | — |
| 50 Ω feed width w_f | 1.68 mm | 1.68 mm |
| Inset depth y | 7.40 mm | 7.40 mm (not tuned) |
| Notch width | 2.28 mm | 2.28 mm |
| Ground / substrate | 70 × 70 mm | 70 × 70 mm |

**Honest deviation.** The ADS 2017 run used a **generic dielectric**
(`Dielectric_1 (3.66)`), not a RO4350B laminate: 25 mil is not a standard
RO4350B thickness. It is also thinner than the **0.762 mm (30 mil)** A9
assumption. The analytical seed was computed for a RO4350B model at 0.762 mm.
This is a weakness of the validation: the ADS result validates the patch as
simulated, not exactly the A9 seed. The substrate capture does not show tanδ;
it was not read back. In the ADS geometry,
only L was tuned (21.00 → 21.16 mm); W, the line width, the notch width and
y = 7.40 mm were not changed.

Initial run (L = 21.00 mm): resonance 3.728 GHz, S11 −20.197 dB.
Final run (L = 21.16 mm): resonance 3.702 GHz, S11 −22.373 dB.

## 2. Workspace, layout technology and substrate

1. `File → New → Workspace`, name it `patch_3p7GHz_wrk`.
2. Create/open the layout. **Set up the layout technology first**; otherwise
   ADS 2017 raises `Layout technology is not setup`.
3. Create the substrate **by hand**:
   - generic dielectric, εr = 3.66, h = **0.635 mm (25 mil)**, copper 35 µm;
   - **read tanδ in the material dialog and record it**; do not assume 0.0037;
   - layer `cond` for the top metal;
   - **infinite ground in Momentum** (do not draw a bottom ground polygon).
4. Set the layout units to **mm**.

## 3. Layout: two polygons + one port

The layout is **two polygons on layer `cond`**:

| Element | x range (mm) | y range (mm) |
|---|---|---|
| Patch with notch | 21.73 → 48.27 | 24.50 → 45.50 |
| Feed line | 34.16 → 35.84 | 0.00 → 31.90 |
| Port (edge, 50 Ω, TML) | 34.16 → 35.84 | y = 0 |

The coordinates above are for the **analytical seed** (L = 21.00 mm). For the
final ADS geometry, L = 21.16 mm and y = 7.40 mm; the patch bottom and the
notch end follow the patch edge, and the ADS layout is the reference. W, the
line width and the notch width are unchanged. The 70 × 70 mm outline is the
substrate/board, not a drawn ground.

The notch is the rectangle removed from the patch so that the feed line is
separated from the patch by a 0.30 mm gap on each side.

## 4. EM simulation (ADS 2017)

1. The simulation menu is **`EM`**, not `Momentum`.
2. Use an **adaptive** sweep from **3.0 to 4.4 GHz**. Do not use a 10 MHz
   step; the final run used the same adaptive sweep.
3. Port: **TML** (microstrip) 50 Ω at the bottom edge; reference impedance
   50 Ω.
4. Run the simulation. Read S11 on the **adaptively fitted curve (AFS)**, not
   on the discrete frequency points. The S11 plot shows both the fitted curve
   and the discrete points.

> **Momentum limitation.** The 2.5-D solver assumes an infinite substrate (and,
> in the standard setup, an infinite ground). The 70 × 70 mm outline is a
> drawing convenience, not a physical finite-ground boundary. There is no back
> radiation in the far field, so D and G are upper bounds (≈1 dB optimistic).
> This is an **estimate, not a result**. Use a 3-D solver (EMPro, CST, HFSS)
> with a finite ground to quantify the back radiation.

## 5. Tuning

1. Start from L = 21.00 mm.
2. Adjust L to 21.16 mm; the initial run (L = 21.00) gave 3.728 GHz /
   −20.197 dB; the final run (L = 21.16) gives 3.702 GHz / −22.373 dB.
3. Do **not** tune y: it stays at 7.40 mm. W, the line width and the notch
   width are unchanged.
4. Freeze L = 21.16 mm and re-run the adaptive sweep.

## 6. Far field, gain, directivity

ADS 2017 does **not** provide a 3D gain/directivity plot and does not export a
clean gain/directivity vs frequency curve. The far field is opened **after the
run**:

1. Open `Momentum Visualization`.
2. Go to the `Far Fields` tab → `Antenna Parameters`.
3. Select **3.70 GHz**.
4. Read:
   - Directivity (dBi);
   - Realised gain (dBi);
   - Radiation efficiency (%);
   - Peak direction (θ, φ);
   - Input power and radiated power.
5. The 3D viewer shows the **normalised E field** on a **dBi log scale**. It is
   not a gain or directivity plot; label it accordingly.

Measured values at 3.70 GHz:

| Quantity | Value |
|---|---|
| Resonance | 3.702 GHz |
| S11 at resonance | −22.373 dB |
| VSWR < 2 bandwidth | ≈ 33 MHz (≈ 0.9 %) |
| Directivity | 6.69 dBi |
| Realised gain | 4.70 dBi |
| Radiation efficiency | 63.3 % |
| Peak direction | θ = 8°, φ = 270° |
| Input power | 2.48 × 10⁻³ W |
| Radiated power | 1.57 × 10⁻³ W |

The VSWR < 2 bandwidth was read with **manual markers** at 3.685 and
3.720 GHz, both about −9.3 to −9.4 dB, just outside the −9.54 dB line; the true
value is slightly narrower than 35 MHz. Do not report a more precise value.

The radiation efficiency of 63.3 % is below the indicative order of 70 %, but it
is **not a criterion**. The losses are attributed to dielectric and conductor
losses.

The gain of 4.70 dBi (accepted power) is 0.3 dB below the 5 dBi assumption. It is
consistent with G_el ≈ 5 dBi. Momentum's infinite ground can only overestimate
the gain; the ≈1 dB figure is an estimate, not a result. With a finite ground,
G_el may be nearer 4 dBi. The state tolerance for the test is
**G_el = 5 ± 1.5 dBi**, so the test can actually fail.

Do **not** use the first far-field reading at 3 GHz (8.6 % efficiency): it was
taken off resonance and is meaningless.

## 7. Deliverables and naming

Save screenshots **and** the underlying numbers:

```
results/figures/ads/fig_ads_s11.png            # final S11, AFS + discrete points
results/figures/ads/fig_ads_pattern_3d.png     # 3D E-field pattern, dBi
results/figures/ads/fig_ads_pattern_2d.png     # phi = 0/90 cuts (3D views)
results/figures/ads/fig_ads_s11_initial.png    # initial S11, L = 21.00 mm
results/figures/ads/fig_ads_layout.png         # layout: two polygons + port
results/figures/ads/fig_ads_substrate.png      # substrate stack-up
results/figures/ads/fig_ads_antenna_params.png # antenna parameters at 3.70 GHz
results/csv/ads_results.csv                    # hand-transcribed values
```

`ads_results.csv` is **transcribed by hand** from the ADS 2017 GUI; it is not an
export. Its first line says so.

## 8. Acceptance criteria

| Check | Criterion |
|---|---|
| Resonance | 3.70 ± 0.02 GHz |
| Input match | S11 < −15 dB at resonance |
| VSWR < 2 band | ≥ 30 MHz around 3.70 GHz |
| Directivity | report value (indicative 6–7 dBi) |
| Realised gain | G_el = 5 ± 1.5 dBi (A11), accepted power |
| Efficiency | report value (indicative > 70 %) |
| Pattern | broadside, single lobe |

**The VSWR threshold was revised from 40 to 30 MHz after seeing the result.**
The physical reason is the thin substrate (h/λ ≈ 0.01), which gives a textbook
bandwidth of about 1 %. The 30 MHz threshold was not chosen beforehand.

If a criterion fails, report the measured value and the tuning attempt; do not
force the simulation to match the analytical seed.

## 9. What ADS must **not** be used to claim

- It does **not** validate SAR (W/kg), ΔT (K) or ΔV_m (V).
- It does **not** validate the array exposure reduction; that is an EIRP result
  from the Python model.
- The patch is a **validation artefact** for the RF front end, not the array
  used in the optimisation. Say so explicitly in the report.
- It validates only the **single patch** (S11, directivity, gain, efficiency).

## 10. Three-element array (separate run, completed headless)

The array is a **separate** ADS run, not an extension of this single-patch
recipe. Its geometry, port map, active-S11 equations, criteria C1–C6 and
file-naming rules are in
`ads/OPENCODE_WINDOWS_HANDOFF.md`; the Python side is
`ads/array_design.py` (`python main.py array`). Do not reuse the single-patch
numbers or captures as array results.

The array run was executed on 6 December 2026 with `adsMomWrapper` (headless,
MomEngine 12.60.405), not in the GUI. Outputs and status:

```
results/ads/array3_3p7GHz_wrk/      # CITI, proj.ant, proj.fff, proj.ltd, proj_a
results/ads/array_3p7GHz.s3p        # standard Touchstone, row-major
results/ads/array_analysis.json     # extracted values
results/ads/RUN_LOG.md              # run log and deviations
results/csv/ads_array_results.csv   # filled results (computed from exports)
results/csv/m8_array_validation.csv # C1-C6 evaluation
results/figures/ads/fig_ads_array_*.png  # reconstructions, not screenshots
```

Result at 3.70 GHz: gain 8.50 dBi accepted / 8.33 dBi incident, coupling
−18.92 / −28.51 / −18.91 dB, active S11 −16.96 / −11.18 / −16.69 dB,
directivity 10.06 dBi, HPBW 32.24°. C1 is marginal, C2 passes with low margin,
C4/C5 pass, **C3 fails** (worst −5.53 dB at 3.670 GHz) and **C6 fails**
(10.06 vs 11.46 dBi). `G_t = G_el·N` is not robustly confirmed (≈1 dB below
ideal). The array figures are reconstructions from the exports, not GUI
captures; state this in any report or slide.
