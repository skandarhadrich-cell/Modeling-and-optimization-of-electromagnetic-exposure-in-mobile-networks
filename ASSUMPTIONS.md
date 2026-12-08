# Assumptions register

Every modelling decision that is **not** explicit in `main.tex` is recorded
here. Items marked **[ASSUMPTION]** are defaults chosen to make the pipeline
run; they must be confirmed or replaced before any result is presented as
scientific evidence.

| ID | Area | Decision | Status |
|----|------|----------|--------|
| A1 | Interference | `P_I` is a **fixed absolute power** calibrated once at `X_ref` (`SIR = 30 dB`), not a fixed ratio. Otherwise `R_b` is constant and the optimisation degenerates. | Locked (user decision) |
| A2 | Geometry | The exposed head sits **0.3 m laterally** from the served UE at 50 m, i.e. ~0.34° of angular separation seen from the BTS. | Locked (user decision) |
| A3 | Scenario B | The 2 cm / 0.2 W terminal case is a **separate feasibility check**, not optimised by `X_BTS`. | Locked (user decision) |
| A4 | Incidence | Tissue fields are computed at **normal incidence**; steering acts on the head through `E_head = E0 · |F(θ_head)|`. Oblique TE/TM Fresnel is deferred to Phase 2. | [ASSUMPTION] |
| A5 | Membrane | `w3 = 0` in the Phase 1 objective. At 3.7 GHz, `ωτ_m ≈ 2.3×10⁸`, so `|ΔV_m| ~ 1e-9 V`; normalising by it is numerically meaningless. `ΔV_m` is still computed for completeness. | [ASSUMPTION] |
| A6 | Thermal | `k`, `c`, `w_b` per layer are literature defaults (see table below). The specification does not provide them. | [ASSUMPTION] T1–T5 |
| A7 | Receiver | `G_r = 0 dBi`, vertical polarisation. | [ASSUMPTION] |
| A8 | SAR averaging | A 1-D cube-window proxy for 10-g SAR is provided, clearly labelled as a proxy, not IEEE/IEC 10-g. The 2 W/kg constraint uses **point** SAR unless stated otherwise. | [ASSUMPTION] |
| A9 | ADS | Analytical seed: inset-fed microstrip patch on a Rogers RO4350B model (εr = 3.66, tanδ = 0.0037, h = 0.762 mm, 35 µm Cu) at 3.7 GHz. The ADS 2017 runs used a **generic dielectric** (`Dielectric_1 (3.66)`, h = 0.635 mm = 25 mil, 35 µm Cu), not a RO4350B laminate; 25 mil is not a standard RO4350B thickness. The array run's `proj.ltd` gives tanδ = 0.0037 (Djordjevic); the single-patch GUI capture does not display it. | [ASSUMPTION / deviation] |
| A10 | Objective | `J(X_ref) = -0.03` in Phase 1, not 1: the positive terms sum to 0.47 because `w3 = 0`, and `w5 = 0.5` enters negatively. Each *term* equals 1 at `X_ref`. With the full `w3 = 0.03`, `J(X_ref) = 0`. | Documented |
| A11 | Power | `P_t` is the **total** array input power; `G_t = G_el · N` with `G_el = 5 dBi`. This is consistent with `X_ref` (10 × 5 dBi = 15 dBi). ADS 2017 gives 4.70 dBi accepted-power gain for the patch; the array gives 8.50 dBi accepted and 8.33 dBi incident. The optimizer reference is **incident power**, so `G_el,eff = 3.56 dBi` for the array. The ADS patch test tolerance is `G_el = 5 ± 1.5 dBi` (documentation only; the optimisation default stays 5 dBi). | Documented |
| A12 | Head geometry | The 1-D planar stack is normalised to the skin surface; lateral extent and curvature are neglected. | Documented |
| A13 | Temperature | `ΔT` is the **SAR-induced increment** `T_with_SAR - T_baseline`, not `max(T) - T_b`. The latter is negative for Scenario A (`-4.3e-7 K`) because surface convection cools the whole head below 37 °C, which would break normalisation. | [ASSUMPTION] |
| A14 | Decision vector | Phase 1 optimises `P_t` for each `N` (N swept 1–16). Beam steering is inactive in the co-located geometry: head and UE are 0.34° apart, while the N=16 HPBW is 6.35°, so `θ0` cannot separate them. Phase 2 adds a separated head/bystander and oblique incidence. | [ASSUMPTION] |
| A15 | 10-g proxy | The moving window is the cube side `(m/ρ)^(1/3)` (~2.1 cm), not twice the side. Still a 1-D proxy, not IEEE/IEC 10-g. | [ASSUMPTION] |
| A16 | Optimal N | `N*` is weight-dependent (fig11): it spans 1–16 across the `w4`/`w6` map, with `N* = 3` at the default weights. The objective is nearly flat in `N`, so `N*` must be reported with the sensitivity map, not as a unique physical constant. | Documented |
| A17 | ADS array | Three identical patches, H-plane, `d = λ/2 = 40.512 mm`, 130 × 70 mm board, three TML 50 Ω ports (P1 left, P2 centre, P3 right). Active S11 is the complex row sum `Sact_i = Σ_j S_ij` at equal excitation. Criteria C1–C6 are pre-registered in `ads/array_design.py`; the ADS 2017 **headless** run was executed on 6 December 2026. Results: C1 marginal (8.50 dBi accepted / 8.33 dBi incident; 0.03/0.14 dB margins), C2 passes with low margin, C4/C5 pass, **C3 fails** (worst −5.53 dB at 3.670 GHz; the 60 MHz window exceeds the 33.66 MHz element band), **C6 fails** (10.06 dBi vs 11.46 dBi ideal). `G_t = G_el·N` is not robustly confirmed (≈1 dB below ideal). No GUI screenshots: array figures are reconstructions from exports. Default mesh, infinite ground, no convergence study. | [ASSUMPTION / disclosed] |

## Thermal defaults (A6)

| Layer | k (W/m·K) | c (J/kg·K) | w_b (s⁻¹) |
|-------|-----------|------------|-----------|
| Skin | 0.37 | 3391 | 0.008 |
| Fat | 0.16 | 2348 | 0.003 |
| Cortical bone | 0.32 | 1313 | 0.001 |
| CSF | 0.62 | 4000 | 0.000 |
| Brain (grey) | 0.565 | 3630 | 0.008 |

Blood: `ρ_b = 1050 kg/m³`, `c_b = 3617 J/kg·K`, `T_b = 37 °C`.
Surface: `h = 10 W/m²·K`, `T_air = 25 °C`.

## Membrane defaults (A5)

`τ_m = 10 ms`, `r_cell = 10 µm`, `C_m = 1 µF/cm²`, `A_eff = π r²`,
`R_m = τ_m / C_cell`.

## Open items to confirm with the supervisor

1. Preferred source for the bioheat parameters (A6) — this is the most
   likely point of reviewer criticism.
2. Whether the 2 W/kg limit must be 10-g averaged (A8).
3. Whether Scenario B should become a second optimisation problem in Phase 2
   (A3).
4. ADS substrate and feed: the ADS 2017 runs used a generic dielectric at
   h = 0.635 mm (25 mil), not the 0.762 mm RO4350B model of A9; tanδ = 0.0037
   is read from `proj.ltd` for the array run. Confirm the fabrication impact.
5. ADS array run (A17): the run is done (headless), with C1 marginal, C2 low
   margin, C4/C5 pass, C3 and C6 fail. Confirm whether a coarse
   mesh-convergence check or a short GUI pass is needed before presenting C1
   as robust; today it is a numerical marginal pass, not a validation.
