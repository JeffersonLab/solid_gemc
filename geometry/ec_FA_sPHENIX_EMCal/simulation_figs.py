#!/usr/bin/env python3
"""Figures for simulation.md: one block's fibers by tower, the block numbers in a sector, and the sector numbers
of the GEMC layout variations (blocks coloured by sPHENIX half, as in the GEMC geometry and the 3D views).

Usage (host python3 with numpy and matplotlib, from this folder; needs the fiber dump of variation sector):
    python3 -I simulation_figs.py     # writes simulation_figs/block_towers.png, sector_blocks.png,
                                      #        sector_numbers_P1back.png, _P2back.png, _P3back.png
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "simulation_figs")
sys.path.insert(0, HERE)

HALF_COLOURS = {1: "#3a6ea5", -1: "#d08a3a"}       # the GEMC box colours: z > 0 half blue, z < 0 half orange

TOWER_COLOURS = {1: "#4c72b0", 2: "#dd8452", 3: "#55a868", 4: "#c44e52"}
PIECE_COLOURS = ["#1f77b4", "#ff7f0e", "#2ca02c", "#d62728", "#9467bd", "#8c564b"]


def block_towers():
    """fiber centres of block row 1 (z > 0 original), in the block frame, coloured by the tower they feed"""
    d = np.array([l.split()[1:] for l in open(os.path.join(HERE, "solid_sphenix_emcal__fiberdump_sector.txt"))
                  if l.startswith("p 1 ")], float)
    tw, x, y = d[:, 2].astype(int), d[:, 3], d[:, 4]
    fig, ax = plt.subplots(figsize=(6.2, 6.0))
    for t in (1, 2, 3, 4):
        m = tw == t
        ax.scatter(x[m], y[m], s=1.2, c=TOWER_COLOURS[t], label=f"tower {t}: {m.sum()} fibers")
        ax.text(x[m].mean(), y[m].mean(), str(t), fontsize=30, weight="bold", ha="center", va="center",
                color="k", bbox=dict(fc="white", ec="none", alpha=0.8))
    ax.set_aspect("equal")
    ax.set_xlabel("block frame x (cm)")
    ax.set_ylabel("block frame y (cm)")
    ax.set_title("Block row 1 seen along its fibers: 2668 fibers, 4 towers\n"
                 "tower = 1 + subx + 2·suby (sPHENIX sub-tower map); fiber centre at mid-length", fontsize=10)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.1), ncol=2, fontsize=8, markerscale=6)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "block_towers.png"), dpi=130)
    plt.close(fig)


def sector_blocks():
    """block numbers 4*(row-1) + phi + 1 in one sector: 24 eta rows x 4 phi blocks, pieces of 4 rows"""
    fig, ax = plt.subplots(figsize=(12, 2.9))
    for row in range(1, 25):
        for phi in range(4):
            ax.add_patch(Rectangle((row - 1, phi), 1, 1, fc=PIECE_COLOURS[(row - 1) // 4], ec="w", lw=1, alpha=0.85))
            ax.text(row - 0.5, phi + 0.5, str(4 * (row - 1) + phi + 1), ha="center", va="center", fontsize=8,
                    color="white")
    for k in range(6):
        ax.text(4 * k + 2, 4.25, f"piece {k + 1}", ha="center", fontsize=9)
    ax.set_xlim(0, 24)
    ax.set_ylim(0, 4.7)
    ax.set_xticks(np.arange(24) + 0.5)
    ax.set_xticklabels([str(r) for r in range(1, 25)], fontsize=7)
    ax.set_yticks(np.arange(4) + 0.5)
    ax.set_yticklabels(["φ 0", "φ 1", "φ 2", "φ 3"], fontsize=8)
    ax.set_xlabel("η row (row 1 at η = 0, the hole side in the layouts; row 24 outward)")
    ax.set_title("Block number in a sector = 4·(row − 1) + φ + 1;  hit id = 10000·sector + 10·block + tower",
                 fontsize=10)
    for s in ax.spines.values():
        s.set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "sector_blocks.png"), dpi=130)
    plt.close(fig)


def sector_numbers(var):
    """GEMC sector numbers of a layout variation at their box centres, coloured by sPHENIX half"""
    rows = list(csv.DictReader(open(os.path.join(HERE, f"solid_sphenix_emcal__sectors_{var}.csv"))))
    fig, ax = plt.subplots(figsize=(7.4, 7.4))
    for r in rows:
        x, y, s = float(r["box_x"]), float(r["box_y"]), int(r["side"])
        ax.scatter(x, y, s=330, c=[HALF_COLOURS[s]], edgecolors="k", linewidths=0.4)
        ax.text(x, y, r["sector"], ha="center", va="center", fontsize=7.5, color="white", weight="bold")
    for rr in (100, 250):
        ax.add_patch(plt.Circle((0, 0), rr, fill=False, ec="red", lw=0.8))
    n = {s: sum(int(r["side"]) == s for r in rows) for s in (1, -1)}
    ax.scatter([], [], s=80, c=[HALF_COLOURS[1]], label=f"z > 0 half (p, GEMC 3a6ea5): {n[1]} sectors")
    ax.scatter([], [], s=80, c=[HALF_COLOURS[-1]], label=f"z < 0 half, mirror image (m, d08a3a): {n[-1]} sectors")
    fs = os.path.join(HERE, f"solid_sphenix_emcal_star__parameters_{var}.txt")
    if os.path.exists(fs):          # STAR corner modules (detector solid_sphenix_emcal_star), 2026-12-22
        sp = {l.split("|")[0].strip(): float(l.split("|")[1]) for l in open(fs)}
        for k in range(1, int(sp["nmodule"]) + 1):
            x, y = sp[f"mod{k}_x"], sp[f"mod{k}_y"]
            ax.add_patch(plt.Rectangle((x - 5.557, y - 5.557), 11.114, 11.114, fc="#2e8b57", ec="k", lw=0.3))
            ax.text(x, y, str(k), ha="center", va="center", fontsize=5, color="white")
        ax.scatter([], [], s=80, marker="s", c="#2e8b57",
                   label=f"STAR corner module k (solid_sphenix_emcal_star; module number {int(sp['mod_number0'])} + k)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.08), fontsize=8, ncol=1)
    ax.set_aspect("equal")
    lim = 1.08 * max(max(abs(float(r["box_x"])), abs(float(r["box_y"]))) for r in rows)
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-lim, lim)
    ax.set_xlabel("X (cm)")
    ax.set_ylabel("Y (cm)")
    ax.set_title(f"{var}: GEMC sector number (id // 10000) at the sector box centre, lab x-y\n"
                 "(physical position, not projected from the target; red: R 100 and 250 cm)", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, f"sector_numbers_{var}.png"), dpi=130)
    plt.close(fig)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    block_towers()
    sector_blocks()
    for v in ("P1back", "P2back", "P3back"):
        sector_numbers(v)
    print("written:", ", ".join(sorted(os.listdir(OUT))))
