#!/usr/bin/env python3
"""Phase 3: numbers for the GEMC geometry of the STAR FCS ECal LAEC, written as GEMC TEXT parameters
solid_star_fecal__parameters_<variation>.txt (read by solid_star_fecal.pl and by the solid_star_fecal hit process).

Usage (host python3, from this folder):
    python3 -I gemc_tables.py module      # one module (4 towers) centred on x = y = 0
    python3 -I gemc_tables.py block3x3    # 3 x 3 modules (36 towers) centred on x = y = 0, for the sampling fraction
    python3 -I gemc_tables.py L2          # the L2 layout (rows, baseline), layout/L2_modules.csv (326 modules, 1304 towers)
    python3 -I gemc_tables.py L1          # the L1 layout (one grid), layout/L1_modules.csv (308 modules, 1232 towers)

Tower numbers come from STAR's WcalGeo1.xml (star_ref/star-sw), the loop end from PLAN decision 4.
Hit id = 1000 * module + 10 * tower (user, 2026-12-19). Module = row of the module table + 1.
Tower 1..4 in a module: 1 (-x, -y), 2 (+x, -y), 3 (-x, +y), 4 (+x, +y), lab frame.
"""
import csv
import math
import os
import sys

DET = "solid_star_fecal"
HERE = os.path.dirname(os.path.abspath(__file__))

# STAR WcalGeo1.xml (WGEO) and PLAN decisions 2 and 4
TOWER_DX = 5.542        # tower face
CLEARANCE = 0.03        # gap between towers
TOWER_PITCH = TOWER_DX + CLEARANCE
MODULE_PITCH = 2 * TOWER_PITCH
N_LAYER = 66            # scintillator layers; 65 lead plates
DZ_SCINT, DZ_PAPER, DZ_LEAD = 0.400, 0.012, 0.150
DZ_STEEL, DZ_PLASTIC = 0.100, 0.50
DZ_LOOP = 1.5           # fiber-loop end, PHENIX drawing (default, user 2026-12-18)
DZ_READOUT = 13.90      # readout end (STAR "space at front (FEEBds)")
Z_FRONT = -62.818       # upstream-most surface (old LAEC shield front)

DZ_STACK = N_LAYER * (DZ_SCINT + 2 * DZ_PAPER) + (N_LAYER - 1) * DZ_LEAD
DZ_TOWER = DZ_LOOP + 2 * (DZ_STEEL + DZ_PLASTIC) + DZ_STACK + DZ_READOUT


def modules(var):
    if var == "module":
        return [(0.0, 0.0)]
    if var == "block3x3":
        return [(i * MODULE_PITCH, j * MODULE_PITCH) for j in (-1, 0, 1) for i in (-1, 0, 1)]
    if var in ("L1", "L2"):
        with open(os.path.join(HERE, "layout", f"{var}_modules.csv")) as f:
            return [(float(r["x_cm"]), float(r["y_cm"])) for r in csv.DictReader(f)]
    sys.exit(f"unknown variation {var}: module, block3x3, L1, L2")


def main(var):
    mods = modules(var)
    h = MODULE_PITCH / 2 - CLEARANCE / 2          # half face of a module (towers' outer edges)
    rmax = max(math.hypot(abs(x) + h, abs(y) + h) for x, y in mods)
    rmin = min(math.hypot(max(abs(x) - h, 0), max(abs(y) - h, 0)) for x, y in mods)
    m_rmin = max(math.floor((rmin - 0.5) * 10) / 10, 0.0)
    m_rmax = math.ceil((rmax + 0.5) * 10) / 10

    P = []
    def put(name, val, unit, desc):
        P.append((name, val, unit, desc))
    put("star_fecal_birks_kB", 0.126, "counts", "Birks kB in mm/MeV (polystyrene, Geant3 BIRK2 0.013 g/cm2/MeV as STAR)")
    put("star_fecal_time_min", 0, "ns", "start of the per-step time window in the hit process")
    put("star_fecal_time_max", 100, "ns", "end of the per-step time window in the hit process")
    put("tower_dx", TOWER_DX, "cm", "tower face (STAR WcalGeo1 DX)")
    put("tower_pitch", TOWER_PITCH, "cm", "tower pitch = face + clearance 0.03")
    put("n_layer", N_LAYER, "counts", "scintillator layers (65 lead plates)")
    put("dz_scint", DZ_SCINT, "cm", "scintillator tile")
    put("dz_paper", DZ_PAPER, "cm", "paper sheet, one on each side of a tile")
    put("dz_lead", DZ_LEAD, "cm", "lead plate")
    put("dz_steel", DZ_STEEL, "cm", "steel plate at each stack end")
    put("dz_plastic", DZ_PLASTIC, "cm", "plastic plate at each stack end")
    put("dz_loop", DZ_LOOP, "cm", "fiber-loop end upstream (air), PHENIX drawing")
    put("dz_readout", DZ_READOUT, "cm", "readout end downstream (air placeholder)")
    put("dz_stack", round(DZ_STACK, 6), "cm", "sensitive stack")
    put("dz_tower", round(DZ_TOWER, 6), "cm", "full tower length")
    put("z_front", Z_FRONT, "cm", "upstream-most surface")
    put("mother_rmin", m_rmin, "cm", "mother tube inner radius")
    put("mother_rmax", m_rmax, "cm", "mother tube outer radius")
    put("nmodule", len(mods), "counts", "modules placed")
    for i, (x, y) in enumerate(mods, 1):
        put(f"mod{i}_x", x, "cm", f"module {i} centre x")
        put(f"mod{i}_y", y, "cm", f"module {i} centre y")

    fn = os.path.join(HERE, f"{DET}__parameters_{var}.txt")
    with open(fn, "w") as f:
        for name, val, unit, desc in P:
            f.write("%-24s | %-12s | %-6s | %s | ec_LA_STAR_FECal | - | gemc_tables.py %s | - | - | -\n"
                    % (name, ("%.6f" % val).rstrip("0").rstrip(".") if isinstance(val, float) else val, unit, desc, var))
    print(f"wrote {os.path.basename(fn)}: {len(mods)} modules, {4*len(mods)} towers, stack {DZ_STACK:.3f} cm, "
          f"tower {DZ_TOWER:.3f} cm, mother R {m_rmin}-{m_rmax} cm")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        sys.exit(__doc__)
    main(sys.argv[1])
