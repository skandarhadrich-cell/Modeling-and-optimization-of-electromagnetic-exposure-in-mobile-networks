"""Write the Touchstone export and the deliverable figures from ADS data."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

ROOT = Path(__file__).resolve().parents[2]
RUN = ROOT / "results" / "ads" / "array3_3p7GHz_wrk"
FIG = ROOT / "results" / "figures" / "ads"
FIG.mkdir(parents=True, exist_ok=True)

data = json.loads((ROOT / "results" / "ads" / "array_analysis.json").read_text())

# --------------------------------------------------------------------------
# Re-read the exported S-matrix
# --------------------------------------------------------------------------
lines = (RUN / "array3.citi").read_text().splitlines()
i0 = lines.index("VAR_LIST_BEGIN")
i1 = lines.index("VAR_LIST_END")
freqs = np.array([float(x) for x in lines[i0 + 1 : i1] if x.strip()])
blocks = []
i = i1 + 1
while i < len(lines):
    if lines[i].strip() == "BEGIN":
        d = []
        i += 1
        while i < len(lines) and lines[i].strip() != "END":
            s = lines[i].strip()
            if s:
                a, b = s.split(",")
                d.append(complex(float(a), float(b)))
            i += 1
        blocks.append(np.array(d))
    i += 1
S = np.zeros((len(freqs), 3, 3), dtype=complex)
for k in range(9):
    r, c = divmod(k, 3)
    S[:, r, c] = blocks[k]
Sact = np.array([S[:, i, :].sum(axis=1) for i in range(3)]).T

# --------------------------------------------------------------------------
# Touchstone .s3p (RI, 50 ohm, GHz)
# Touchstone v1 is row-major for 3 ports: S11 S12 S13, then S21 S22 S23,
# then S31 S32 S33.  (Only 1- and 2-port files use the S11 S21 S12 S22 order.)
# --------------------------------------------------------------------------
order = [(0, 0), (0, 1), (0, 2), (1, 0), (1, 1), (1, 2), (2, 0), (2, 1), (2, 2)]
s3p = ROOT / "results" / "ads" / "array_3p7GHz.s3p"
with s3p.open("w", encoding="ascii", newline="\n") as fh:
    fh.write("! ADS 2017 Momentum array export -- 3-element H-plane patch array\n")
    fh.write("! Project: array3_3p7GHz_wrk   Cell: proj\n")
    fh.write("! Ports: P1 left, P2 centre, P3 right; reference 50 ohm\n")
    fh.write("! Adaptive 3.0-4.4 GHz, AFS fitted curve, 250 points\n")
    fh.write("! Data order (Touchstone v1, row-major, one row per line):\n")
    fh.write("!   S11 S12 S13 / S21 S22 S23 / S31 S32 S33\n")
    fh.write("# GHz S RI R 50.0\n")
    for f, m in zip(freqs / 1e9, S):
        for row in range(3):
            vals = [f"{m[row, c].real:.10e} {m[row, c].imag:.10e}" for c in range(3)]
            prefix = f"{f:.10f} " if row == 0 else ""
            fh.write(prefix + " ".join(vals) + "\n")
print("wrote", s3p)

# Labelled CSV as an unambiguous cross-check for the Linux parser.
csv_s = ROOT / "results" / "ads" / "array_3p7GHz_smatrix.csv"
with csv_s.open("w", encoding="ascii", newline="\n") as fh:
    names = ["S11", "S12", "S13", "S21", "S22", "S23", "S31", "S32", "S33"]
    fh.write("freq_GHz," + ",".join(f"{n}_re,{n}_im" for n in names) + "\n")
    for f, m in zip(freqs / 1e9, S):
        row = [f"{f:.10f}"]
        for r, c in order:
            row += [f"{m[r, c].real:.10e}", f"{m[r, c].imag:.10e}"]
        fh.write(",".join(row) + "\n")
print("wrote", csv_s)

# --------------------------------------------------------------------------
# Geometry / layout figure
# --------------------------------------------------------------------------
BOARD_W, BOARD_H = 130.0, 70.0
W, L = 26.54, 21.16
FEED_W, NOTCH_W, INSET = 1.68, 2.28, 7.40
PATCH_BOTTOM = 35.0 - L / 2.0
PATCH_TOP = 35.0 + L / 2.0
FEED_TOP = PATCH_BOTTOM + INSET
CENTERS = [65.0 - 40.512, 65.0, 65.0 + 40.512]
SPACING = 40.512

fig, ax = plt.subplots(figsize=(10.2, 6.1))
ax.add_patch(Rectangle((0, 0), BOARD_W, BOARD_H, facecolor="#eef4fa", edgecolor="k", lw=1.1))
for idx, cx in enumerate(CENTERS, start=1):
    left, right = cx - W / 2.0, cx + W / 2.0
    patch = [
        (left, PATCH_BOTTOM), (cx - NOTCH_W / 2, PATCH_BOTTOM),
        (cx - NOTCH_W / 2, FEED_TOP), (cx + NOTCH_W / 2, FEED_TOP),
        (cx + NOTCH_W / 2, PATCH_BOTTOM), (right, PATCH_BOTTOM),
        (right, PATCH_TOP), (left, PATCH_TOP),
    ]
    ax.add_patch(plt.Polygon(patch, closed=True, facecolor="#b87333", edgecolor="k", lw=0.9))
    ax.add_patch(Rectangle((cx - FEED_W / 2, 0), FEED_W, FEED_TOP,
                           facecolor="#b87333", edgecolor="k", lw=0.8))
    ax.plot([cx], [0], marker="s", ms=7, color="#c0392b", zorder=6)
    ax.text(cx, -4.0, f"P{idx}", color="#c0392b", fontsize=9, ha="center", va="top")
    ax.text(cx, PATCH_TOP + 8.0, f"Element {idx}", fontsize=8.5, ha="center")

ax.annotate("", xy=(CENTERS[1], BOARD_H + 5.0), xytext=(CENTERS[2], BOARD_H + 5.0),
            arrowprops=dict(arrowstyle="<->", color="#1f4e79"))
ax.text((CENTERS[1] + CENTERS[2]) / 2, BOARD_H + 6.5,
        f"d = {SPACING:.3f} mm = λ/2", color="#1f4e79", fontsize=8.5, ha="center")
ax.annotate("", xy=(CENTERS[1] - W / 2, PATCH_TOP + 3.0), xytext=(CENTERS[1] + W / 2, PATCH_TOP + 3.0),
            arrowprops=dict(arrowstyle="<->", color="#2e7d32"))
ax.text(CENTERS[1], PATCH_TOP + 4.2, f"W = {W:.2f} mm", color="#2e7d32", fontsize=8, ha="center")
ax.annotate("", xy=(CENTERS[1] - W / 2 - 2.2, PATCH_BOTTOM),
            xytext=(CENTERS[1] - W / 2 - 2.2, PATCH_TOP),
            arrowprops=dict(arrowstyle="<->", color="#2e7d32"))
ax.text(CENTERS[1] - W / 2 - 3.3, (PATCH_BOTTOM + PATCH_TOP) / 2, f"L = {L:.2f} mm",
        color="#2e7d32", fontsize=8, rotation=90, va="center", ha="right")

ax.set_xlim(-12, BOARD_W + 12)
ax.set_ylim(-12, BOARD_H + 12)
ax.set_aspect("equal")
ax.set_xlabel("x (mm)")
ax.set_ylabel("y (mm)")
ax.set_title("Array layout as built in the ADS 2017 Momentum project — 3 elements, d = λ/2\n"
             "Redrawn from proj_a coordinates (no GUI screenshot available); board outline is drawing only",
             fontsize=10)
ax.grid(alpha=0.18)
fig.tight_layout()
fig.savefig(FIG / "fig_ads_array_layout.png", dpi=220)
plt.close(fig)

# --------------------------------------------------------------------------
# Substrate definition card
# --------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8.4, 4.4))
ax.axis("off")
rows = [
    ("Substrate material", "Dielectric_1 (generic dielectric)"),
    ("Relative permittivity εr", "3.66"),
    ("Loss tangent tan δ", "0.0037 (Djordjevic) — read in proj.ltd"),
    ("Substrate height h", "0.635 mm (25 mil)"),
    ("Copper thickness", "35 µm"),
    ("Top metal layer", "cond"),
    ("Ground", "PERFECT_CONDUCTOR, infinite in Momentum"),
    ("Top boundary", "OPEN (air)"),
    ("Frequency", "3.700 GHz"),
]
table = ax.table(cellText=[[a, b] for a, b in rows],
                 colLabels=["Parameter", "Value"],
                 cellLoc="left", colLoc="left", loc="center")
table.auto_set_font_size(False)
table.set_fontsize(9)
table.scale(1.0, 1.55)
for (r, c), cell in table.get_celld().items():
    if r == 0:
        cell.set_facecolor("#dbe5f1")
        cell.set_text_props(weight="bold")
    cell.set_edgecolor("#8899aa")
ax.set_title("Substrate / material definition used in the Momentum run\n"
             "Read from proj.ltd (material-dialog equivalent); no GUI screenshot; tan δ not assumed",
             fontsize=10)
fig.tight_layout()
fig.savefig(FIG / "fig_ads_array_substrate_tand.png", dpi=220)
plt.close(fig)

# --------------------------------------------------------------------------
# S-matrix figure
# --------------------------------------------------------------------------
fg = freqs / 1e9
passive = [(0, 0, "S11", "#1f4e79"), (1, 1, "S22", "#2e7d32"), (2, 2, "S33", "#b26a00")]
coupl = [(1, 0, "S21", "#c0392b"), (2, 0, "S31", "#7b3fa0"), (2, 1, "S32", "#00838f")]

fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.2, 7.2), sharex=True,
                               gridspec_kw={"height_ratios": [1.35, 1]})
for i, j, name, col in passive:
    ax1.plot(fg, 20 * np.log10(np.abs(S[:, i, j])), color=col, lw=1.5, label=f"passive {name}")
for i, j, name, col in coupl:
    ax1.plot(fg, 20 * np.log10(np.abs(S[:, i, j])), color=col, lw=1.4, ls="--", label=f"coupling {name}")
ax1.axvline(3.70, color="k", lw=0.8, ls=":")
ax1.axhline(-15, color="#c0392b", lw=0.8, ls=":")
ax1.set_ylabel("magnitude (dB)")
ax1.set_ylim(-45, 0)
ax1.grid(alpha=0.25)
ax1.legend(ncol=3, fontsize=8, loc="lower center")
ax1.set_title("ADS 2017 Momentum 3×3 S-matrix — adaptive 3.0–4.4 GHz, AFS curve\n"
              "Dotted horizontal line: C4 coupling threshold −15 dB; dotted vertical: 3.70 GHz",
              fontsize=10)
for i, j, name, col in passive + coupl:
    ph = np.degrees(np.angle(S[:, i, j]))
    jump = np.where(np.abs(np.diff(ph)) > 180.0)[0] + 1
    x = np.insert(fg, jump, np.nan)
    y = np.insert(ph, jump, np.nan)
    ax2.plot(x, y, color=col, lw=1.2,
             ls="-" if (i, j) in [(0, 0), (1, 0), (2, 0)] else "--")
ax2.axvline(3.70, color="k", lw=0.8, ls=":")
ax2.set_xlabel("frequency (GHz)")
ax2.set_ylabel("phase (deg, wrapped)")
ax2.grid(alpha=0.25)
fig.tight_layout()
fig.savefig(FIG / "fig_ads_array_smatrix.png", dpi=220)
plt.close(fig)

# --------------------------------------------------------------------------
# Active S11 figure (dB and phase)
# --------------------------------------------------------------------------
cols = ["#1f4e79", "#c0392b", "#2e7d32"]
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(9.2, 7.2), sharex=True,
                               gridspec_kw={"height_ratios": [1.4, 1]})
for i in range(3):
    ax1.plot(fg, 20 * np.log10(np.abs(Sact[:, i])), color=cols[i], lw=1.6, label=f"Sact{i+1}")
ax1.axvspan(3.67, 3.73, color="#f2c14e", alpha=0.22, label="3.67–3.73 GHz band")
ax1.axhline(-10, color="#c0392b", lw=1.0, ls="--", label="−10 dB")
ax1.axvline(3.70, color="k", lw=0.8, ls=":")
for i in range(3):
    j = int(np.argmin(np.abs(Sact[:, i])))
    ax1.plot(fg[j], 20 * np.log10(abs(Sact[j, i])), "o", color=cols[i], ms=4.5,
             mec="k", mew=0.4)
    ax1.plot(3.70, 20 * np.log10(abs(Sact[i0, i])), "s", color=cols[i], ms=4.0,
             mfc="none", mew=0.9)
text_lines = ["minima = 3.70 GHz markers (equal excitation, 0°):"]
for i in range(3):
    a = data["active"][f"sact{i+1}"]
    text_lines.append(f"Sact{i+1}: {a['min_db']:.2f} dB @ {a['min_freq_ghz']:.3f} GHz")
w = data["worst_active"]
text_lines.append(f"worst in 3.67-3.73: {w['db']:.2f} dB @ {w['freq_ghz']:.3f} GHz (Sact{w['element']})")
ax1.text(0.02, 0.06, "\n".join(text_lines), transform=ax1.transAxes,
         fontsize=7.8, va="bottom", ha="left",
         bbox=dict(boxstyle="round,pad=0.35", fc="white", ec="#8899aa", alpha=0.92))
ax1.set_ylabel("|Sact| (dB)")
ax1.set_ylim(-20, 0)
ax1.grid(alpha=0.25)
ax1.legend(ncol=1, fontsize=7.8, loc="center left")

# zoom on the pre-registered band
axins = ax1.inset_axes([0.58, 0.10, 0.40, 0.44])
for i in range(3):
    axins.plot(fg, 20 * np.log10(np.abs(Sact[:, i])), color=cols[i], lw=1.2)
axins.axvspan(3.67, 3.73, color="#f2c14e", alpha=0.25)
axins.axhline(-10, color="#c0392b", lw=0.9, ls="--")
axins.axvline(3.70, color="k", lw=0.7, ls=":")
axins.set_xlim(3.63, 3.77)
axins.set_ylim(-19, 1)
axins.grid(alpha=0.25)
axins.tick_params(labelsize=7)
axins.set_title("zoom 3.63–3.77 GHz", fontsize=7.5)
ax1.set_title("Complex active S11 = row sum of the 3×3 S-matrix (equal excitation, 0°)\n"
              "Computed from the exported complex S-matrix; band and −10 dB line as specified",
              fontsize=10)
for i in range(3):
    ax2.plot(fg, np.degrees(np.angle(Sact[:, i])), color=cols[i], lw=1.4)
ax2.axvline(3.70, color="k", lw=0.8, ls=":")
ax2.set_xlabel("frequency (GHz)")
ax2.set_ylabel("phase(Sact) (deg)")
ax2.grid(alpha=0.25)
fig.tight_layout()
fig.savefig(FIG / "fig_ads_array_active_s11.png", dpi=220)
plt.close(fig)

# --------------------------------------------------------------------------
# Far field: read proj.fff
# --------------------------------------------------------------------------
def read_fff(path: Path):
    cuts = []
    cur = None
    for ln in path.read_text().splitlines():
        s = ln.strip()
        if s.startswith("#Begin cut"):
            cur = []
            cuts.append(cur)
        elif s.startswith("#End cut"):
            cur = None
        elif s and not s.startswith("#") and cur is not None:
            a = s.split()
            if len(a) >= 6:
                cur.append([float(x) for x in a[:6]])
    return cuts


cuts = read_fff(RUN / "proj.fff")
Dmax = data["antenna"]["directivity"]

# 3D pattern
theta = np.array([row[0] for row in cuts[0]])
phi = np.array([c[0][1] for c in cuts])
E = np.zeros((len(phi), len(theta)))
for k, c in enumerate(cuts):
    a = np.array(c)
    E[k, :] = np.sqrt(a[:, 2] ** 2 + a[:, 3] ** 2 + a[:, 4] ** 2 + a[:, 5] ** 2)
E_db = 10 * np.log10(np.maximum(E**2, 1e-9)) + Dmax  # dBi, E normalised to global max

TH, PH = np.meshgrid(np.radians(theta), np.radians(phi))
floor = Dmax - 25.0
R = np.clip(E_db - floor, 0.0, None)
X = R * np.sin(TH) * np.cos(PH)
Y = R * np.sin(TH) * np.sin(PH)
Z = R * np.cos(TH)

fig = plt.figure(figsize=(8.2, 7.0))
ax = fig.add_subplot(111, projection="3d")
norm = plt.Normalize(Dmax - 25, Dmax)
colors = plt.cm.viridis(norm(E_db))
surf = ax.plot_surface(X, Y, Z, facecolors=colors, rstride=2, cstride=2,
                       linewidth=0, antialiased=True, shade=False)
mappable = plt.cm.ScalarMappable(norm=norm, cmap="viridis")
mappable.set_array(E_db)
cbar = fig.colorbar(mappable, ax=ax, shrink=0.62, pad=0.08)
cbar.set_label("directivity (dBi)")
ax.set_xlabel("x")
ax.set_ylabel("y")
ax.set_zlabel("z")
ax.set_title("ADS 2017 Momentum far field at 3.70 GHz, equal 1 V / 0° excitation\n"
             f"Upper hemisphere, pattern scaled to D_max = {Dmax:.2f} dBi (peak θ = "
             f"{data['antenna']['theta_peak']:.1f}°, φ = {data['antenna']['phi_peak']:.0f}°)",
             fontsize=10)
ax.view_init(elev=28, azim=-55)
fig.tight_layout()
fig.savefig(FIG / "fig_ads_array_pattern_3d.png", dpi=220)
plt.close(fig)

# 2D cut in the array plane (phi=0 and phi=180)
a0 = np.array(cuts[0])
a180 = np.array(cuts[180])
e0 = np.sqrt(a0[:, 2] ** 2 + a0[:, 3] ** 2 + a0[:, 4] ** 2 + a0[:, 5] ** 2)
e180 = np.sqrt(a180[:, 2] ** 2 + a180[:, 3] ** 2 + a180[:, 4] ** 2 + a180[:, 5] ** 2)
ang = np.concatenate([-a180[::-1, 0], a0[:, 0]])
edb = np.concatenate([10 * np.log10(e180[::-1] ** 2) + Dmax,
                      10 * np.log10(e0**2) + Dmax])
j = int(np.argmax(edb))
target = edb[j] - 3.0
mask = edb >= target
lo = j
while lo > 0 and mask[lo - 1]:
    lo -= 1
hi = j
while hi < len(edb) - 1 and mask[hi + 1]:
    hi += 1
def cross(i1, i2):
    return ang[i1] + (target - edb[i1]) * (ang[i2] - ang[i1]) / (edb[i2] - edb[i1])
lo_c = cross(lo, lo - 1) if lo > 0 else ang[0]
hi_c = cross(hi, hi + 1) if hi < len(edb) - 1 else ang[-1]
hpbw = hi_c - lo_c

fig, ax = plt.subplots(figsize=(9.0, 5.0))
ax.plot(ang, edb, color="#1f4e79", lw=1.6, label="φ = 0°/180° cut")
ax.axhline(target, color="#c0392b", ls="--", lw=0.9, label="−3 dB")
for x in (lo_c, hi_c):
    ax.axvline(x, color="#c0392b", ls=":", lw=0.8)
ax.axvline(0, color="k", lw=0.6, ls=":")
ax.annotate("", xy=(lo_c, target - 1.2), xytext=(hi_c, target - 1.2),
            arrowprops=dict(arrowstyle="<->", color="#c0392b"))
ax.text((lo_c + hi_c) / 2, target - 2.0, f"HPBW = {hpbw:.1f}°",
        color="#c0392b", ha="center", fontsize=9)
ax.set_xlim(-90, 90)
ax.set_ylim(Dmax - 25, Dmax + 1)
ax.set_xlabel("θ in the plane containing the array axis (deg)")
ax.set_ylabel("directivity (dBi)")
ax.grid(alpha=0.25)
ax.legend(fontsize=8, loc="lower center")
ax.set_title("ADS 2017 Momentum φ = 0°/180° far-field cut at 3.70 GHz\n"
             f"HPBW = {hpbw:.1f}°  (C5: 34° ± 6°)", fontsize=10)
fig.tight_layout()
fig.savefig(FIG / "fig_ads_array_pattern_2d_phi0.png", dpi=220)
plt.close(fig)

# --------------------------------------------------------------------------
# Antenna parameters card
# --------------------------------------------------------------------------
fig, ax = plt.subplots(figsize=(8.6, 5.6))
ax.axis("off")
rows = [
    ("Frequency", "3.700 GHz"),
    ("Directivity", f"{data['antenna']['directivity']:.3f} dBi"),
    ("Gain (accepted power)", f"{data['antenna']['gain']:.3f} dBi"),
    ("Radiation efficiency", f"{data['antenna']['efficiency']:.2f} %  (= G/D)"),
    ("Peak direction", f"θ = {data['antenna']['theta_peak']:.2f}°, φ = {data['antenna']['phi_peak']:.0f}°"),
    ("Radiated power", f"{data['antenna']['prad']:.6e} W"),
    ("Accepted power", f"{data['antenna']['pin_derived']:.6e} W  (derived: Prad/η)"),
    ("Effective angle", f"{data['antenna']['effective_angle_sr']:.4f} sr"),
    ("HPBW, φ = 0° plane", f"{hpbw:.2f}°"),
    ("Port weighting", "yes — 3 ports, 1 V, 0°, 50 Ω (proj.vpl)"),
    ("Gain reference", "accepted power (IEEE gain; ADS Momentum)"),
]
table = ax.table(cellText=[[a, b] for a, b in rows],
                 colLabels=["Antenna parameter", "Value"],
                 cellLoc="left", colLoc="left", loc="center")
table.auto_set_font_size(False)
table.set_fontsize(9)
table.scale(1.0, 1.55)
for (r, c), cell in table.get_celld().items():
    if r == 0:
        cell.set_facecolor("#dbe5f1")
        cell.set_text_props(weight="bold")
    cell.set_edgecolor("#8899aa")
ax.set_title("ADS 2017 Momentum Antenna Parameters at 3.70 GHz\n"
             "Source: proj.ant far-field calculation with equal port weighting",
             fontsize=10)
fig.tight_layout()
fig.savefig(FIG / "fig_ads_array_antenna_params.png", dpi=220)
plt.close(fig)

print("figures written to", FIG)
