#!/usr/bin/env python3
"""Figures for layout.md. Usage: python3 -I layout_figs.py [outdir]   (default layout/figs)"""
import sys, os, math
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir
import layout_study as L

out = sys.argv[1] if len(sys.argv) > 1 else "layout/figs"
os.makedirs(out, exist_ok=True)
cands, _ = L.candidates()
HE3 = L.TARGETS["SIDIS He3"]
D = {k: L.dfront(k) for k in L.LOOPS}

CIRC = ((L.R_IN, "tab:red", "-", "R 70 inner guidance / acceptance"), (L.R_ACC[1], "tab:red", "--", "R 137 acceptance outer"),
        (L.R_CORNER, "k", ":", "R 141 corner limit"), (L.R_CRYO, "k", "-", "R 144 cryostat"),
        (L.GEM5["rmax"], "tab:green", "--", "R 99 GEM 5 outer"), (80.0, "tab:purple", ":", "R 80 LASPD inner"))

def circles(ax, lab=True):
    for r, c, ls, t in CIRC:
        ax.add_patch(Circle((0, 0), r, fill=False, ec=c, ls=ls, lw=1.0, label=t if lab else None))

def draw_modules(ax, mods, color_rows=True):
    ys_ = sorted(set(round(y, 3) for _, y in mods))
    cmap = plt.get_cmap("tab20")
    for x, y in mods:
        c = cmap(ys_.index(round(y, 3)) % 20) if color_rows else "0.75"
        ax.add_patch(Rectangle((x - L.HF, y - L.HF), 2 * L.HF, 2 * L.HF, fc=c, ec="k", lw=0.5, alpha=0.85))
        ax.plot([x - L.HF, x + L.HF], [y, y], c="k", lw=0.2); ax.plot([x, x], [y - L.HF, y + L.HF], c="k", lw=0.2)

def frame(ax, lim=150):
    ax.set_aspect("equal"); ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim); ax.set_xlabel("x (cm)")

# 1. the unit: one module
fig, (a1, a2) = plt.subplots(1, 2, figsize=(13, 4.2), gridspec_kw=dict(width_ratios=[1, 3.2]))
for i in (-1, 1):
    for j in (-1, 1):
        a1.add_patch(Rectangle((i * L.PT / 2 - L.TOW / 2, j * L.PT / 2 - L.TOW / 2), L.TOW, L.TOW, fc="0.6", ec="k"))
a1.add_patch(Rectangle((-L.HF, -L.HF), 2 * L.HF, 2 * L.HF, fill=False, ec="tab:blue", lw=1.5, ls="--"))
a1.plot(0, 0, "o", ms=3, c="w", mec="k")
a1.text(0, -L.HF - 1.6, f"module face {2*L.HF:.3f} cm, pitch {L.PM:.3f} cm", ha="center", fontsize=8)
a1.text(-L.PT / 2, L.PT / 2, f"tower\n{L.TOW} cm", ha="center", va="center", fontsize=7)
a1.set_aspect("equal"); a1.set_xlim(-8, 8); a1.set_ylim(-9, 7.5); a1.axis("off")
a1.set_title("face seen from the target:\n2 x 2 towers (4 channels), central leaky-fibre hole", fontsize=9)
cols = {"loop": "#c6dbef", "fee": "#fdd0a2", "stack": "#969696", "steel": "#d62728", "plastic": "#2ca02c"}
for k, (y0, lab) in zip(("phenix", "star"), ((1.0, "PHENIX drawing (default)"), (0.0, "STAR box (WcalGeo1)"))):
    for n, a, b in L.zlayers(k):
        a2.add_patch(Rectangle((a, y0), b - a, 0.7, fc=cols[n], ec="k", lw=0.4))
    a2.text(L.Z_FRONT - 1, y0 + 0.35, lab, ha="right", va="center", fontsize=8)
    z1 = L.Z_FRONT + L.depth(k)
    a2.text(z1 + 0.5, y0 + 0.35, f"{L.depth(k):.1f} cm, back at z = {z1:.1f}", va="center", fontsize=8)
for n, t in (("loop", "fibre loops\n(+ STAR LED box)"), ("stack", "Pb/scint stack 37.73 cm = 18.0 X0"), ("fee", "readout end\n13.9 cm")):
    a, b = [(a, b) for nn, a, b in L.zlayers("star") if nn == n][0]
    a2.text((a + b) / 2, -0.35, t, ha="center", va="top", fontsize=7)
a2.axvline(L.Z_FRONT, c="k", lw=0.8, ls=":"); a2.text(L.Z_FRONT, 1.85, "old LAEC front z = -62.8", fontsize=7, ha="center")
a2.axvline(L.GEM5["z"] - L.GEM5["halfdz"], c="tab:green", lw=1.2); a2.text(4.4, 1.85, "GEM 5 (R < 99)", fontsize=7, color="tab:green")
a2.set_xlim(-110, 30); a2.set_ylim(-1.3, 2.1); a2.set_yticks([]); a2.set_xlabel("z (cm), beam ->")
a2.set_title("side: fibre-loop end towards the target; steel (red) and plastic (green) plates at both stack ends", fontsize=9)
fig.tight_layout(); fig.savefig(os.path.join(out, "unit_module.png"), dpi=110); plt.close(fig)

# 2. patterns L1 vs L2
fig, axs = plt.subplots(1, 2, figsize=(13, 6.6))
for ax, n in zip(axs, ("L1", "L2")):
    mods = cands[n][0]
    draw_modules(ax, mods, color_rows=(n == "L2")); circles(ax, lab=(n == "L1")); frame(ax)
    ax.set_title(f"{n}: {len(mods)} modules = {4*len(mods)} towers (of 374 / 1496)", fontsize=10)
axs[0].set_ylabel("y (cm)"); axs[0].legend(loc="upper right", fontsize=6, framealpha=0.9)
fig.tight_layout(); fig.savefig(os.path.join(out, "patterns_L1_L2.png"), dpi=100); plt.close(fig)

# 3. L2 front with per-row counts
mods = cands["L2"][0]
fig, ax = plt.subplots(figsize=(8.2, 7.6))
draw_modules(ax, mods); circles(ax); frame(ax, 152)
for y in sorted(set(round(v, 3) for _, v in mods)):
    n = sum(1 for _, v in mods if abs(v - y) < 1e-3)
    ax.text(148, y, f"{n}", fontsize=6, va="center", ha="left")
ax.text(148, 146, "modules\nper row", fontsize=6, ha="left")
ax.set_ylabel("y (cm)"); ax.legend(loc="lower left", fontsize=6, framealpha=0.9)
ax.set_title(f"L2 seen from the target: {len(mods)} modules in "
             f"{len(set(round(v, 3) for _, v in mods))} rows, row on y = 0", fontsize=10)
fig.tight_layout(); fig.savefig(os.path.join(out, "L2_front.png"), dpi=110); plt.close(fig)

# 4. depth maps, L2, both loop-end depths
xf, yf = L.sample_tracks(60000, seed=11)
m = L.raster(mods)
fig, axs = plt.subplots(1, 2, figsize=(12.5, 5.8))
for ax, k in zip(axs, ("phenix", "star")):
    t = L.track_metrics(m, HE3, xf, yf, L.stack_z(D[k]))
    sc = ax.scatter(xf, yf, c=t["x0"], s=0.6, cmap="viridis", vmin=0, vmax=18.5, rasterized=True)
    circles(ax, lab=False); frame(ax, 142)
    ax.set_title(f"{L.LOOP_LABEL[k]}, d = {D[k]:.2f} cm\nno absorber {100*np.mean(~t['hit']):.1f} %, "
                 f"< 16 X0 {100*np.mean(t['x0']<16):.1f} %", fontsize=9)
    ax.set_xlabel("x at z = -62.8 cm (cm)")
axs[0].set_ylabel("y at z = -62.8 cm (cm)")
cb = fig.colorbar(sc, ax=axs, shrink=0.85); cb.set_label("X0 of Pb/scint along the straight track (He3 target)")
fig.savefig(os.path.join(out, "L2_depth_maps.png"), dpi=100, bbox_inches="tight"); plt.close(fig)

# 5. side view (R vs z)
fig, ax = plt.subplots(figsize=(11, 5.4))
def band(z0, z1, r0, r1, c, lab, hatch=None, alpha=0.5, ec="k"):
    ax.add_patch(Rectangle((z0, r0), z1 - z0, r1 - r0, fc=c, ec=ec, lw=0.5, alpha=alpha, hatch=hatch, label=lab))
for k, r0, r1 in (("phenix", 70, 105), ("star", 105, 141)):
    for n, a, b in L.zlayers(k):
        lab = {"loop": "loop end", "fee": "readout end (13.9 cm)", "stack": "Pb/scint stack 37.7 cm"}.get(n) if k == "phenix" else None
        band(a, b, r0, r1, cols[n], lab)
    ax.text(L.Z_FRONT + 0.8, r0 + 2, "PHENIX drawing" if k == "phenix" else "STAR box", fontsize=8)
band(*L.OLD_Z, *L.OLD_R, "none", "old LAEC shower block", hatch="//", alpha=1.0)
for d, lab, c in ((L.LASPD, "LASPD", "tab:purple"), (L.GEM4, "GEM 4", "tab:blue"), (L.GEM5, "GEM 5", "tab:green")):
    band(d["z"] - d["halfdz"], d["z"] + d["halfdz"], d["rmin"], d["rmax"], c, lab, alpha=0.9)
ax.axhline(L.R_CRYO, c="k", lw=1.5); ax.text(-98, L.R_CRYO + 1, "cryostat inner wall R 144", fontsize=8)
zz = np.array([-100, 20])
for R, c, lab in ((L.R_ACC[0], "tab:red", "13.7 deg (R 70 at front)"), (L.R_ACC[1], "tab:red", "25.5 deg (R 137 at front)")):
    th = math.atan(R / (L.Z_FRONT - HE3))
    ax.plot(zz, (zz - HE3) * math.tan(th), c=c, lw=1)
    ax.text(zz[1] + 1, (zz[1] - HE3) * math.tan(th), lab, fontsize=7, color=c, va="center")
th = math.radians(14.85)
ax.plot(zz, (zz - HE3) * math.tan(th), c="tab:orange", lw=1, ls="--")
ax.text(zz[1] + 1, (zz[1] - HE3) * math.tan(th) + 3, "FA max 14.85 deg", fontsize=7, color="tab:orange", va="center")
ax.set_xlim(-100, 45); ax.set_ylim(55, 175); ax.set_xlabel("z (cm)"); ax.set_ylabel("R (cm)")
ax.set_title("Side view (schematic): loop-end-upstream tower, PHENIX-drawing loop end (default) at R 70-105, STAR box at R 105-141;\n"
             "straight tracks from the He3 target", fontsize=10)
ax.legend(loc="upper left", fontsize=7, ncol=2)
fig.tight_layout(); fig.savefig(os.path.join(out, "side_view.png"), dpi=110); plt.close(fig)

# 6. dead-depth scan
ds = np.arange(0, 20.1, 1.0)
mideal = L.annulus_mask(L.R_IN, L.R_CORNER)
old = L.track_metrics(L.annulus_mask(*L.OLD_R), HE3, xf, yf, L.OLD_Z, L.OLD_X0EFF)
res = []
for d in ds:
    a = L.track_metrics(m, HE3, xf, yf, L.stack_z(d)); b = L.track_metrics(mideal, HE3, xf, yf, L.stack_z(d))
    res.append((np.mean(~a["hit"]), np.mean(a["x0"] < 16), np.mean(~b["hit"]), np.mean(b["x0"] < 16)))
res = 100 * np.array(res)
fig, ax = plt.subplots(figsize=(7.5, 4.6))
ax.plot(ds, res[:, 0], "o-", c="tab:blue", label="L2: no absorber")
ax.plot(ds, res[:, 1], "s-", c="tab:blue", mfc="none", label="L2: < 16 X0")
ax.plot(ds, res[:, 2], "o--", c="0.5", label="ideal annulus 70-141: no absorber")
ax.plot(ds, res[:, 3], "s--", c="0.5", mfc="none", label="ideal annulus: < 16 X0")
ax.axhline(100 * np.mean(~old["hit"]), c="tab:red", lw=1, label="old LAEC: no absorber")
ax.axhline(100 * np.mean(old["x0"] < 16), c="tab:red", lw=1, ls=":", label="old LAEC: < 16 X0")
for d, t in ((D["phenix"], "loop end, PHENIX drawing"), (D["star"], "loop end, STAR box")):
    ax.axvline(d, c="k", lw=0.6, ls=":"); ax.text(d + 0.2, 1, t, rotation=90, fontsize=7, va="bottom")
ax.set_xlabel("dead depth in front of the stack d (cm)"); ax.set_ylabel("% of tracks (He3, R 70-137 at the front)")
ax.set_ylim(0, 50); ax.legend(fontsize=7, loc="upper left", ncol=2); ax.grid(alpha=0.3)
fig.tight_layout(); fig.savefig(os.path.join(out, "dead_depth_scan.png"), dpi=110); plt.close(fig)
print("figures in", out)
