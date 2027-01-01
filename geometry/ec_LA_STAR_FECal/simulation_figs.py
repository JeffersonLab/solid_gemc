#!/usr/bin/env python3
"""Figures for simulation.md: the GEMC tower along z, one module in lab x-y with its tower ids, and the L2 and
L1 module numbers. Numbers are read from solid_star_fecal__parameters_<L2|L1>.txt (written by gemc_tables.py).

Usage (host python3 with matplotlib, from this folder):
    python3 -I simulation_figs.py        # writes simulation_figs/tower_side.png, module_ids.png, L2_ and L1_module_numbers.png
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "simulation_figs")


def params(var="L2"):
    p = {}
    with open(os.path.join(HERE, f"solid_star_fecal__parameters_{var}.txt")) as f:
        for line in f:
            k, v = [s.strip() for s in line.split("|")[:2]]
            p[k] = float(v)
    return p


def tower_side(p):
    zf, dl, dst, dpl, dsk, dro = p["z_front"], p["dz_loop"], p["dz_steel"], p["dz_plastic"], p["dz_stack"], p["dz_readout"]
    parts = [("fiber-loop end (air)", dl, "#ffffff"), ("steel", dst, "#888888"), ("plastic", dpl, "#aaaaff"),
             ("Pb/scint stack (sensitive)", dsk, "#88dd88"), ("steel", dst, "#888888"), ("plastic", dpl, "#aaaaff"),
             ("readout end (air)", dro, "#ffffff")]
    fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 5.6), gridspec_kw={"height_ratios": [1, 1.2]})
    z = zf
    for name, dz, col in parts:
        a1.add_patch(Rectangle((z, 0), dz, 1, fc=col, ec="k", lw=0.6))
        z += dz
    a1.add_patch(Rectangle((zf + dl, -0.08), 2 * (dst + dpl) + dsk, 1.16, fc="none", ec="red", lw=1.5, ls="--"))
    a1.text(zf + dl + 0.5 * (2 * (dst + dpl) + dsk), 1.18, "tower box (copied volume, sensitive): stack + plates, %.3f cm"
            % (2 * (dst + dpl) + dsk), color="red", ha="center", fontsize=9)
    a1.text(zf + dl / 2, 0.5, "loop\n%.1f" % dl, ha="center", va="center", fontsize=8)
    a1.text(zf + dl + dst + dpl + dsk / 2, 0.5, "66 x (paper 0.012 + scint 0.4 + paper 0.012) + 65 x Pb 0.15 = %.3f cm" % dsk,
            ha="center", va="center", fontsize=9)
    a1.text(zf + dl + 2 * (dst + dpl) + dsk + dro / 2, 0.5, "readout end %.1f\n(light guide, SiPM, FEE:\nnot modelled)" % dro,
            ha="center", va="center", fontsize=8)
    marks = [zf, zf + dl + dst + dpl, zf + dl + dst + dpl + dsk, zf + p["dz_tower"]]
    for m, ha in zip(marks, ["right", "left", "center", "center"]):
        a1.annotate("%.3f" % m, (m, 0), (m, -0.45), ha=ha, fontsize=8, arrowprops=dict(arrowstyle="-", lw=0.5))
    a1.set_xlim(zf - 1, zf + p["dz_tower"] + 1)
    a1.set_ylim(-0.7, 1.45)
    a1.set_yticks([])
    a1.set_xlabel("z (cm), beam direction; target at z = -350 cm upstream (left)")
    a1.set_title("GEMC tower along z (all 1304 towers identical)")
    # zoom on the upstream end
    z = zf + dl
    seq = [("steel 0.1", dst, "#888888"), ("plastic 0.5", dpl, "#aaaaff")]
    for i in range(4):
        seq += [("paper", p["dz_paper"], "#ffeeaa"), ("scint 0.4", p["dz_scint"], "#88dd88"), ("paper", p["dz_paper"], "#ffeeaa"),
                ("Pb 0.15", p["dz_lead"], "#555555")]
    for name, dz, col in seq:
        a2.add_patch(Rectangle((z, 0), dz, 1, fc=col, ec="k", lw=0.4))
        if name != "paper":
            a2.text(z + dz / 2, 1.05, name, rotation=60, fontsize=7, ha="left", va="bottom")
        z += dz
    a2.axvline(zf + dl + dst + dpl, color="k", lw=0.8, ls=":")
    a2.text(zf + dl + dst + dpl + 0.02, -0.25, "stack starts %.3f" % (zf + dl + dst + dpl), fontsize=8)
    a2.set_xlim(zf + dl - 0.1, z + 0.1)
    a2.set_ylim(-0.4, 2.0)
    a2.set_yticks([])
    a2.set_xlabel("z (cm), zoom on the upstream end; paper 0.012 cm on both sides of each tile (thin yellow)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "tower_side.png"), dpi=130)
    plt.close(fig)


def module_ids(p):
    half, pitch = p["tower_dx"] / 2, p["tower_pitch"]
    fig, ax = plt.subplots(figsize=(5.2, 5.2))
    for t, (sx, sy) in enumerate([(-1, -1), (1, -1), (-1, 1), (1, 1)], 1):
        cx, cy = sx * pitch / 2, sy * pitch / 2
        ax.add_patch(Rectangle((cx - half, cy - half), 2 * half, 2 * half, fc="#88dd88", ec="k"))
        ax.text(cx, cy + 0.6, "tower %d" % t, ha="center", fontsize=10)
        ax.text(cx, cy - 0.6, "id 1000 m + %d" % (10 * t), ha="center", fontsize=10)
    ax.annotate("", (-pitch / 2 - half, -pitch - 0.3), (-pitch / 2 + half, -pitch - 0.3), arrowprops=dict(arrowstyle="<->"))
    ax.text(-pitch / 2, -pitch - 0.9, "%.3f cm" % p["tower_dx"], ha="center", fontsize=9)
    ax.annotate("", (-pitch / 2, pitch + 0.3), (pitch / 2, pitch + 0.3), arrowprops=dict(arrowstyle="<->"))
    ax.text(0, pitch + 0.6, "pitch %.3f cm (gap 0.03)" % pitch, ha="center", fontsize=9)
    ax.plot(0, 0, "k+")
    ax.text(0.15, 0.15, "module centre\n(mod<m>_x, mod<m>_y)", fontsize=8)
    ax.set_xlim(-pitch - 1, pitch + 1)
    ax.set_ylim(-pitch - 1.5, pitch + 1.5)
    ax.set_aspect("equal")
    ax.set_xlabel("x (cm, lab)")
    ax.set_ylabel("y (cm, lab)")
    ax.set_title("module m, lab x-y (viewed from downstream)")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "module_ids.png"), dpi=130)
    plt.close(fig)


def module_numbers(p, var):
    n = int(p["nmodule"])
    hm = p["tower_pitch"] - 0.015
    fig, ax = plt.subplots(figsize=(10, 10))
    for m in range(1, n + 1):
        x, y = p[f"mod{m}_x"], p[f"mod{m}_y"]
        ax.add_patch(Rectangle((x - hm, y - hm), 2 * hm, 2 * hm, fc="#ddf5dd", ec="k", lw=0.4))
        ax.text(x, y, str(m), ha="center", va="center", fontsize=5.5)
    for r in (70, 140):
        ax.add_patch(plt.Circle((0, 0), r, fill=False, ls=":", lw=0.6))
    ax.set_xlim(-150, 150)
    ax.set_ylim(-150, 150)
    ax.set_aspect("equal")
    ax.set_xlabel("x (cm, lab)")
    ax.set_ylabel("y (cm, lab)")
    ax.set_title(f"{var}: module number m (hit id = 1000 m + 10 t), lab x-y viewed from downstream; circles R 70, 140 cm")
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"{var}_module_numbers.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    p = params("L2")
    tower_side(p)
    module_ids(p)
    module_numbers(p, "L2")
    module_numbers(params("L1"), "L1")
    print("wrote", ", ".join(sorted(os.listdir(OUT))))
