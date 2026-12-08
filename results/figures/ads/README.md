# ADS 2017 captures, reconstructions and results

Two separate ADS 2017 runs feed the report:

- **single patch** — GUI run, values transcribed by hand; figures 14–20 are
  real GUI captures;
- **three-element array** — headless `adsMomWrapper` run, values computed from
  the exports; figures 21–28 are **reconstructions**, never screenshots.

## Single patch (GUI)

Keysight ADS 2017, GUI, notch-fed patch on a generic dielectric
(εr = 3.66, h = 0.635 mm, 25 mil; not a RO4350B laminate). The report includes
figures 14–20; the files here feed them.

| File | Content | Status |
|---|---|---|
| `fig_ads_s11.png` | Final S11 (magnitude + phase), AFS curve + discrete points, m1 at 3.702 GHz / −22.373 dB | used (Fig. 14) |
| `fig_ads_pattern_3d.png` | 3D radiation pattern at 3.70 GHz (E field, normalised, dBi) | used (Fig. 15) |
| `fig_ads_pattern_2d.png` | φ = 0° and φ = 90° cuts (3D views with cut line) | used (Fig. 16) |
| `fig_ads_s11_initial.png` | Initial S11, L = 21.00 mm, m1 at 3.728 GHz / −20.197 dB | used (Fig. 17) |
| `fig_ads_layout.png` | Layout: two polygons + port | used (Fig. 18) |
| `fig_ads_substrate.png` | Substrate stack-up (25 mil, 0.635 mm) | used (Fig. 19) |
| `fig_ads_antenna_params.png` | Antenna parameters at 3.70 GHz (D, G, efficiency, peak direction) | used (Fig. 20) |

### Measured results

| Quantity | Value |
|---|---|
| Resonance | 3.702 GHz |
| S11 | −22.4 dB (marker −22.373 dB) |
| VSWR < 2 bandwidth | ≈ 33 MHz (≈ 0.9 %) |
| Directivity | 6.69 dBi |
| Gain (accepted power) | 4.70 dBi |
| Radiation efficiency | 63.3 % |
| Peak direction | θ = 8°, φ = 270° |
| Input / radiated power | 2.48e-3 W / 1.57e-3 W |

### Honest limitations

- ADS 2017 used h = 0.635 mm (25 mil), thinner than the 0.762 mm A9 seed.
- Momentum assumes an infinite substrate and infinite ground; the 70 × 70 mm
  outline is a drawing convenience. There is no back radiation, so D and G are
  upper bounds (≈1 dB optimistic; estimate, not result).
- Far-field values were read at a single frequency (3.70 GHz); no clean
  gain/directivity vs frequency export.
- The VSWR < 2 bandwidth was read with manual markers at 3.685 and 3.720 GHz,
  just outside the −9.54 dB line; the true value is slightly narrower than
  35 MHz.
- Values were transcribed by hand from the GUI, not exported; see
  `results/csv/ads_results.csv`.
- No measurement validation.

## Three-element array (headless)

Run on 6 December 2026 with `adsMomWrapper` (MomEngine 12.60.405). The files
feed report figures 21 and 23–28 (figure 22 is the Python array-factor
prediction). Every array image is a **reconstruction from the exports** (`proj_a`, `proj.ltd`, `array3.citi`, `proj.ant`, `proj.fff`), not a
GUI screenshot.

| File | Content | Status |
|---|---|---|
| `fig_ads_array_layout.png` | Layout redrawn from `proj_a` coordinates | used (Fig. 21) |
| `fig_ads_array_smatrix.png` | 3×3 S-matrix, passive + coupling, 3.0–4.4 GHz | used (Fig. 23) |
| `fig_ads_array_active_s11.png` | Complex active S11, 3 elements, C3 window | used (Fig. 24) |
| `fig_ads_array_pattern_2d_phi0.png` | φ = 0°/180° directivity cut, HPBW 32.24° | used (Fig. 25) |
| `fig_ads_array_pattern_3d.png` | 3D pattern, upper hemisphere, Dmax 10.06 dBi | used (Fig. 26) |
| `fig_ads_array_antenna_params.png` | Antenna parameters rebuilt from `proj.ant` | used (Fig. 27) |
| `fig_ads_array_substrate_tand.png` | Substrate rebuilt from `proj.ltd` (tanδ 0.0037) | used (Fig. 28) |

### Measured results at 3.70 GHz

| Quantity | Value |
|---|---|
| Gain, accepted power | 8.502 dBi |
| Gain, incident power | 8.329 dBi |
| Effective element gain `G_el,eff` | 3.56 dBi |
| S21 / S31 / S32 | −18.92 / −28.51 / −18.91 dB |
| Active S11 P1 / P2 / P3 | −16.96 / −11.18 / −16.69 dB |
| Passive VSWR < 2 band | 3.6858–3.7195 GHz (33.66 MHz) |
| Active VSWR < 2 bands | 34.19 / 28.07 / 33.68 MHz |
| Directivity | 10.056 dBi |
| Radiation efficiency | 69.93 % |
| HPBW (φ = 0°) | 32.24° |
| Peak direction | θ = 8.48°, φ = 270° |

Criteria: C1 marginal (0.03 dB accepted, fails by 0.14 dB incident), C2 passes
with low margin, C3 fails (worst −5.53 dB at 3.670 GHz), C4/C5 pass, C6 fails
(10.06 vs 11.46 dBi). The C3 failure is dominated by the element bandwidth:
the 60 MHz window exceeds the 33.66 MHz passive band. The coupling signature
is the centre element degrading from −22.98 dB passive to −11.18 dB active.

### Honest limitations

- No GUI screenshots; all figures are reconstructions from the exports.
- Default mesh (891 unknowns), no mesh-convergence study.
- Infinite substrate and ground, so D and G are optimistic by ≈1 dB.
- Active S11 computed from the exported S-matrix, not read in Data Display.
- Pins P2/P3 needed an association fix; coordinates and ports unchanged.
- The Touchstone file was regenerated row-major from the canonical CITI export.
- No measurement validation.
- C1 is a numerical marginal pass, not a robust validation.

## Scope reminder

ADS validates the **RF antenna only** (S11, pattern, gain, directivity). It does
not validate SAR, temperature or the membrane potential. Do not label the ADS
results as a biological validation. The single patch and the array are separate
runs; do not mix their numbers.

The full procedure, coordinates and acceptance criteria are in
`ads/ADS_RECIPE.md`. The array run log is `results/ads/RUN_LOG.md`.
