# ADS 2017 array run log

- Date: 2026-12-06
- Machine / Windows version: DESKTOP-KR7TNR6 / Windows 10 Home 10.0.19045
- ADS version / build: ADS 2017, Momentum MomEngine_64 12.60.405 (*), built Oct 6 2017
- Project path: `C:\Users\shadr\Desktop\Ads`
- Workspace path: `C:\Users\shadr\Desktop\Ads\results\ads\array3_3p7GHz_wrk`

## Pre-flight
- Layout technology: ok. `proj.ltd` V2 stack: `Dielectric_1` (eps_r = 3.66, tanD = 0.0037, Djordjevic) on 0.635 mm, 35 um copper on mask `cond`, `PERFECT_CONDUCTOR` bottom, `OPEN` top. `-T` and `-DB` both passed ("Substrate valid from 3 GHz to 4.4 GHz!").
- Substrate tanD read: **0.0037** (source: `proj.ltd`, `MATERIAL Dielectric_1 ... LOSSTANGENT=0.0037 ... DJORDJEVIC`). The GUI material dialog was not opened because the run was headless; the value was read from the project material file, not assumed.
- Port weighting available: **yes**. `proj.vpl` has three `PORT` entries, amplitude 1 V, phase 0 deg, 50 ohm reference. Verified by three separate far-field runs: P1 only gave D = 6.267 dBi / G = 4.134 dBi, P2 only gave D = 5.700 / G = 3.422, all three gave D = 10.056 / G = 8.502; doubling all amplitudes scaled Prad by 4 and left D and G unchanged.
- Touchstone export: **available**. `proj.sio` -> `siodump -c array3.citi proj.sio` (250 AFS points), then a column-major Touchstone v1 writer produced `results/ads/array_3p7GHz.s3p` (GHz, RI, 50 ohm). Validated by reading it back with scikit-rf 2.3.0: 3 ports, 250 points, Z0 = 50 ohm, S11 = -21.855 dB at 3.70 GHz, reciprocity error 0.0.
- Far-field gain reference: **accepted** (ADS Momentum antenna parameters; G = 4*pi*U/Pacc). Cross-checked: Prad/eta = 7.20565e-3 W and the S-matrix accepted power (incident 7.5e-3 W minus reflected 2.94e-4 W) agree.
- Panel cross-check: the existing single-patch capture `Antenna Parameters.PNG` shows that the ADS panel labels the accepted power **"Input power (Watts)"** and also prints **"Radiation efficiency (%)"**. The array `proj.ant` CLI output omits those two lines, so the array values were derived as Pacc = Prad/eta = 7.20565e-3 W and eta = 69.9252 %, using the same definitions. The same capture gives the single element D = 6.691 dBi, G = 4.705 dBi, eta = 63.29 %, Pin = 2.48169e-3 W, matching the handoff's 4.70 dBi element gain and confirming the 0.0025 W/port amplitude convention.

## Run
- Sweep: adaptive **3.0-4.4 GHz**, AFS, 250 output points; 3.70 GHz is an exact grid point.
- Mesh changes: none. Default Momentum mesh generated at 4.4 GHz: 891 unknowns (861 edge currents; 480 rectangular + 14 non-rectangular quadrilateral + 7 triangular cells).
- Warnings / errors: the first `-M` failed because pins P2 and P3 were not associated with the conductor ("Pin P2/P3 is not fully connected to a conductive piece of mask layout"; final error "At least one port pin or bondwire end is not fully connected"). Fixed by rewriting the `BEGIN_ASSOC` nodes in `proj_a` from `N2`/`N3` to the working `N1` form and the shape/net labels to `P1`; **no polygon coordinate, port position or port order changed**. `-T`, `-DB`, `-M`, `-3D`, `-CD`, `-FF` then all exited 0. No mesh warning in the final run.
- Runtime: mesh about 4.5 min; `-3D` 4.2 s; `-CD` 0.1 s; `-FF` 0.5 s. Adaptive sweep reached 100 % frequency coverage.

## Results
- Passive minima: S11 = -21.9508 dB @ 3.7049 GHz; S22 = -22.9833 dB @ 3.7000; S33 = -21.8633 dB @ 3.7000.
- At 3.70 GHz: S11 = -21.8547 dB / 8.4007 deg; S22 = -22.9833 / 4.5220; S33 = -21.8633 / 15.7870.
- Couplings at 3.70 GHz: S21 = -18.9151 dB / 56.9537 deg; S31 = -28.5136 / -126.0128; S32 = -18.9070 / 56.3620.
- Active minima (all at 3.700 GHz): Sact1 = -16.9569 dB, Sact2 = -11.1822 dB, Sact3 = -16.6919 dB.
- Active VSWR < 2 bands: 34.19 MHz (Sact1, 3.68499-3.71918 GHz), 28.07 MHz (Sact2, 3.68597-3.71404), 33.68 MHz (Sact3, 3.68473-3.71842).
- Worst active over 3.67-3.73 GHz: **-5.5300 dB at 3.670 GHz (Sact1, lower band edge)**. At the upper edge 3.730 GHz the worst is Sact2 at -6.6985 dB.
- Far field at 3.70 GHz, equal 1 V / 0 deg on P1/P2/P3: D = 10.0560 dBi, G = 8.5024 dBi, eta = 69.9252 %, peak theta/phi = 8.4810 deg / 270 deg, Prad = 5.03856e-3 W, Pacc = 7.20565e-3 W, HPBW(phi = 0/180) = 32.2353 deg.
- Passive VSWR < 2 band (S11): 3.68584-3.71949 GHz (33.65 MHz), interpolated -9.542 dB crossings.

## Criteria
- C1: **pass** -> 8.502 dBi (9.47 +/- 1.0 dBi; lower bound 8.47; margin only 0.03 dB, marginal).
- C2: **pass** -> 8.502 dBi (9.77 +/- 1.5 dBi; lower bound 8.27; margin 0.23 dB).
- C3: **fail** -> worst -5.53 dB at 3.670 GHz (Sact1); per-element VSWR < 2 bandwidth only 28.1-34.2 MHz. The passive match is itself narrow: S11 VSWR < 2 band 3.6858-3.7195 GHz (33.7 MHz).
- C4: **pass** -> |S21| = -18.92 dB, |S31| = -28.51 dB, |S32| = -18.91 dB, all <= -15 dB at 3.70 GHz.
- C5: **pass** -> HPBW = 32.24 deg in the phi = 0/180 deg plane (34 +/- 6 deg; allowed 28-40).
- C6: **fail (indicative)** -> D = 10.056 dBi (11.5 +/- 1.0 dBi; 0.44 dB below the 10.5 dBi lower bound).

## Deviations and missing data
- **No ADS GUI.** The build and every solver step were driven headlessly through the documented `adsMomWrapper` CLI (`-T`, `-DB`, `-M`, `-3D`, `-CD`, `-FF`). The combined `-O` mode exceeded the Windows command-line length, so the steps were run separately.
- **No GUI screenshots.** `fig_ads_array_layout.png` and `fig_ads_array_substrate_tand.png` are reconstructions from `proj_a` and `proj.ltd`; the other figures are plotted from `array3.citi`, `proj.ant` and `proj.fff`. Each figure states its source; none is a screen capture.
- **Active S11 was not computed in ADS Data Display.** It is the complex row sum of the exported 3x3 S-matrix, evaluated with `numpy` in `analyze_array.py`. This is mathematically identical to the Data Display expressions in the handoff, and the values were cross-checked with scikit-rf reading the `.s3p` (Sact1/2/3 = -16.957 / -11.182 / -16.692 dB at 3.70 GHz, matching the CITI). It was not computed from dB readings.
- The 130 x 70 mm board outline is a drawing convenience and is **not part of the EM geometry**; Momentum uses an infinite substrate and infinite ground, as specified. The outline is shown in the layout figure only.
- **Pin-connectivity fix:** the association nodes `N2`/`N3` were rewritten to the working `N1` form and the shape/net labels unified to `P1`; no coordinate, port position or port order changed. The resulting 3x3 matrix is reciprocal to machine precision (max |Sij - Sji| = 0.0) and passive (max singular value 0.983); the three ports remain distinct (S21 = -18.9 dB, not a short).
- **Mesh:** no convergence study or manual refinement. The default mesh (891 unknowns) was used; the adaptive frequency sweep reached 100 %. Absolute gain/directivity therefore carry the usual Momentum mesh uncertainty (about +/-0.5 dB), which matters for C1 (0.03 dB margin) and C6 (0.44 dB short).
- The single-patch reference `results/csv/ads_results.csv` was not present at the expected path, so the C1/C2 comparisons use the 9.47 / 9.77 dBi values stated in the handoff, not a re-read single-patch CSV.
- The vpl amplitude convention makes 1 V correspond to 0.0025 W per port in the far-field engine; the absolute Prad/Pacc scale with that convention. The ratio (eta) and D/G are independent of it: doubling all amplitudes left D = 10.056 dBi and G = 8.502 dBi unchanged and scaled Prad by exactly 4.
- ADS `proj.ant` does not print input/accepted power; Pacc is derived as Prad/eta and cross-checked against the S-matrix (0.0075 W incident - 0.000294 W reflected = 0.007206 W).
- The far-field cuts in `proj.fff` cover theta = 0..90 deg for each phi (ground plane); the phi = 0/180 HPBW is formed by joining the two half-cuts through broadside. The 3D pattern is the upper hemisphere, scaled to D_max.

## Files written
- `results/csv/ads_array_results.csv`
- `RUN_LOG.md`
- `results/ads/array_3p7GHz.s3p`
- `results/ads/array_3p7GHz_smatrix.csv` (extra labelled cross-check)
- `results/ads/array_analysis.json` (all extracted numbers)
- `results/ads/analyze_array.py`, `results/ads/export_and_plot.py` (scripts)
- `results/figures/ads/fig_ads_array_layout.png`
- `results/figures/ads/fig_ads_array_substrate_tand.png`
- `results/figures/ads/fig_ads_array_smatrix.png`
- `results/figures/ads/fig_ads_array_active_s11.png`
- `results/figures/ads/fig_ads_array_pattern_3d.png`
- `results/figures/ads/fig_ads_array_pattern_2d_phi0.png`
- `results/figures/ads/fig_ads_array_antenna_params.png`
- Momentum project: `results/ads/array3_3p7GHz_wrk/` (`proj_a`, `proj.pin`, `proj.prt`, `proj.sti`, `proj.ltd`, `proj.sio`, `proj.ant`, `proj.fff`, `array3.citi`, `array3.ds`, ...)
