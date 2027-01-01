#!/usr/bin/env python3
"""LAEC layout study with STAR FCS ECal (PHENIX PbSc) modules: 2D placement + straight-track metrics.

Usage:  python3 -I layout_study.py [outdir]      (default outdir: layout/)

Unit: one PHENIX module = 2x2 towers, never split. Tower numbers from star-sw WcalGeo1.xml (star_ref/star-sw/).
Modules are parallel to the beam (z), fibre-loop end towards the target (orientation decided 2026-12-18); their
upstream-most surface is at the old LAEC front (decision 2).
Layouts (transverse arrangement of the module faces):
  L1  one global square grid, best (x0, y0) offset
  L2  horizontal rows of modules, mirror-symmetric about y = 0; each row's runs centred in the row's free gap
Loop-end depth in front of the stack (unknown, two cases):
  phenix ~1.5 cm (default) of fibre loops (PHENIX NIM Fig. 1 estimate) + 0.6 cm plates  -> d = 2.1 cm
  star  STAR's 18.37 cm loop space (WcalGeo1, includes their LED enclosure) + 0.6 cm plates -> d = 18.97 cm
"""
import sys, os, math, csv
import numpy as np
from scipy import ndimage

# ---- tower (WcalGeo1.xml) -------------------------------------------------------------------------
TOW, CLR = 5.542, 0.03                     # tower face, clearance between towers (cm)
PT = TOW + CLR                             # tower pitch 5.572
PM = 2 * PT                                # module pitch 11.144
NL, DZP, DZS, DZPB = 66, 0.012, 0.400, 0.150
STACK = NL * (DZS + 2 * DZP) + (NL - 1) * DZPB          # 37.734
STEEL, PLAST, FEE = 0.10, 0.50, 13.90                   # FEE: readout end, STAR value (close to the real hardware)
LOOPS = {"phenix": 1.5, "star": 18.37}                     # loop end in front of the stack
LOOP_LABEL = {"phenix": "loop end ~1.5 cm (PHENIX drawing)", "star": "loop end 18.37 cm (STAR box)"}
# X0 (cm): Pb 0.5612, polystyrene 42.4, paper ~60 (negligible)
X0_PB, X0_SC, X0_PA = 0.5612, 42.4, 60.0
X0_STACK = (NL - 1) * DZPB / X0_PB + NL * DZS / X0_SC + 2 * NL * DZP / X0_PA
X0_EFF = STACK / X0_STACK
RM = 5.6                                   # Moliere radius (cm), STAR FCS email
SMAX_X0 = 6.0                              # shower-max depth for the containment metric (X0 along the track)

def dfront(loop):
    """Dead depth in front of the stack: loops + steel + plastic plates."""
    return LOOPS[loop] + STEEL + PLAST

def depth(loop):
    return LOOPS[loop] + 2 * (STEEL + PLAST) + STACK + FEE

# ---- SoLID envelope (moved SIDIS geometry) ------------------------------------------------------------
Z_FRONT = -62.818                          # old LAEC shield front = upstream-most surface
R_IN = 70.0                                # inner guidance (user, 2026-12-18): module inner edge R >= 70
R_ACC = (70.0, 137.0)                      # acceptance sample at the front plane (inner edge moved with R_IN)
R_CORNER, R_CRYO = 141.0, 144.0            # outer corner limit, cryostat inner wall
TARGETS = {"SIDIS He3": -350.0, "J/psi LH2": -315.0}
GEM5 = dict(z=5.0, halfdz=0.80025, rmin=42.0, rmax=99.0)
GEM4 = dict(z=-68.0, halfdz=0.80025, rmin=32.0, rmax=135.0)
LASPD = dict(z=-65.0, halfdz=0.5, rmin=80.0, rmax=135.0)
STOCK = 374

def zlayers(loop):
    """(name, z0, z1) of the tower slices from upstream to downstream, loop end upstream."""
    seq = [("loop", LOOPS[loop]), ("steel", STEEL), ("plastic", PLAST), ("stack", STACK),
           ("plastic", PLAST), ("steel", STEEL), ("fee", FEE)]
    out, z = [], Z_FRONT
    for n, d in seq:
        out.append((n, z, z + d)); z += d
    return out

def stack_z(d):
    return (Z_FRONT + d, Z_FRONT + d + STACK)

# old LAEC (ec_segmented_moved, solid_SIDIS_ec_largeangle): shower 194 x (0.05 Pb + 0.15 scint + gaps), R 83-137
OLD_R = (83.0, 137.0)
OLD_Z = (-35.0 - 45.395 / 2, -35.0 + 45.395 / 2)
OLD_X0 = 194 * (0.05 / X0_PB + 0.15 / X0_SC)
OLD_X0EFF = 45.395 / OLD_X0

# ---- module placement -----------------------------------------------------------------------------------
HF = (PM - CLR) / 2                        # half outer face of a module (11.114/2)

def rmin_rmax(xc, yc):
    x1, x2, y1, y2 = xc - HF, xc + HF, yc - HF, yc + HF
    rmax = math.hypot(max(abs(x1), abs(x2)), max(abs(y1), abs(y2)))
    dx = 0.0 if x1 <= 0 <= x2 else min(abs(x1), abs(x2))
    dy = 0.0 if y1 <= 0 <= y2 else min(abs(y1), abs(y2))
    return math.hypot(dx, dy), rmax

def fits(xc, yc):
    rmin, rmax = rmin_rmax(xc, yc)
    return rmax <= R_CORNER + 1e-9 and rmin >= R_IN - 1e-9

def layout_grid(x0, y0):
    n = int(R_CORNER // PM) + 2
    return [(x0 + i * PM, y0 + j * PM) for j in range(-n, n + 1) for i in range(-n, n + 1)
            if fits(x0 + i * PM, y0 + j * PM)]

def layout_rows(y0):
    """Rows of pitch PM at y = y0 + j*PM. A row clear of the hole is one centred run; a row crossing the hole is two
    runs, each centred in its gap between the hole (R_IN) and the outer corner limit (R_CORNER)."""
    mods, n = [], int(R_CORNER // PM) + 2
    for j in range(-n, n + 1):
        yc = y0 + j * PM
        y1, y2 = yc - HF, yc + HF
        ymax = max(abs(y1), abs(y2))
        ymin = 0.0 if y1 <= 0 <= y2 else min(abs(y1), abs(y2))
        if ymax >= R_CORNER:
            continue
        xout = math.sqrt(R_CORNER ** 2 - ymax ** 2)
        if ymin >= R_IN:
            k = int((2 * xout + CLR) // PM)
            xs = [(-(k - 1) / 2 + i) * PM for i in range(k)]
        else:
            xin = math.sqrt(R_IN ** 2 - ymin ** 2)
            k = int((xout - xin + CLR) // PM)
            c = (xin + xout) / 2
            xr = [c + (-(k - 1) / 2 + i) * PM for i in range(k)]
            xs = [-x for x in xr[::-1]] + xr
        mods += [(x, yc) for x in xs if fits(x, yc)]
    return mods

L2_Y0 = 0.0                                # a row centred on y = 0: mirror-symmetric, best of the symmetric offsets

def baseline_L2():
    """Rows mirror-symmetric about y = 0, one row centred on the beam axis (see the offset table in summary.md)."""
    return layout_rows(L2_Y0)

def towers(mods):
    t = []
    for xc, yc in mods:
        for sx in (-0.5, 0.5):
            for sy in (-0.5, 0.5):
                t.append((xc + sx * PT, yc + sy * PT))
    return np.array(t)

# ---- raster of the active tower faces -----------------------------------------------------------------
RES, HALF = 0.05, 150.0
NPIX = int(2 * HALF / RES)

def raster(mods):
    m = np.zeros((NPIX, NPIX), bool)                       # [iy, ix]
    h = TOW / 2
    for tx, ty in towers(mods):
        ix0, ix1 = int((tx - h + HALF) / RES + 0.5), int((tx + h + HALF) / RES + 0.5)
        iy0, iy1 = int((ty - h + HALF) / RES + 0.5), int((ty + h + HALF) / RES + 0.5)
        m[iy0:iy1, ix0:ix1] = True
    return m

def annulus_mask(r0, r1):
    g = (np.arange(NPIX) + 0.5) * RES - HALF
    rr = np.hypot(g[None, :], g[:, None])
    return (rr >= r0) & (rr <= r1)

def lookup(m, x, y):
    ix = ((x + HALF) / RES).astype(int); iy = ((y + HALF) / RES).astype(int)
    ok = (ix >= 0) & (ix < NPIX) & (iy >= 0) & (iy < NPIX)
    out = np.zeros(x.shape, bool)
    out[ok] = m[iy[ok], ix[ok]]
    return out

# ---- tracks ---------------------------------------------------------------------------------------------
def sample_tracks(n, seed=1, r=R_ACC):
    """Uniform in area over the acceptance annulus at the front plane."""
    rng = np.random.default_rng(seed)
    rr = np.sqrt(rng.uniform(r[0] ** 2, r[1] ** 2, n)); ph = rng.uniform(0, 2 * np.pi, n)
    return rr * np.cos(ph), rr * np.sin(ph)

def track_metrics(m, ztgt, xf, yf, zab, x0eff=X0_EFF):
    za, zb = zab
    L = Z_FRONT - ztgt
    tanx, tany = xf / L, yf / L
    sec = np.sqrt(1 + tanx ** 2 + tany ** 2)
    theta = np.degrees(np.arctan(np.hypot(xf, yf) / L))
    dz = 0.25
    zs = np.arange(za + dz / 2, zb, dz)
    inside = np.zeros((len(zs), len(xf)), bool)
    for k, z in enumerate(zs):
        s = z - ztgt
        inside[k] = lookup(m, tanx * s, tany * s)
    x0 = inside.sum(0) * dz * sec / x0eff
    hit = inside.any(0)
    first = np.argmax(inside, 0)
    zsm = zs[first] + SMAX_X0 * x0eff / sec
    f = int(0.2 / RES)
    mc = m[: NPIX // f * f, : NPIX // f * f].reshape(NPIX // f, f, NPIX // f, f).mean((1, 3)) > 0.5
    dist = ndimage.distance_transform_edt(mc) * 0.2
    s = zsm - ztgt
    ix = ((tanx * s + HALF) / 0.2).astype(int).clip(0, dist.shape[1] - 1)
    iy = ((tany * s + HALF) / 0.2).astype(int).clip(0, dist.shape[0] - 1)
    dsm = np.where(hit, dist[iy, ix], 0.0)
    return dict(theta=theta, x0=x0, hit=hit, dsm=dsm)

def metrics(t, xf, yf):
    rf = np.hypot(xf, yf)
    core = (rf >= R_ACC[0] + 10) & (rf <= R_ACC[1] - 10)
    return dict(miss=np.mean(~t["hit"]), miss_core=np.mean(~t["hit"][core]), lt10=np.mean(t["x0"] < 10),
                lt16=np.mean(t["x0"] < 16), cont1=np.mean(t["dsm"] >= RM),
                th=(t["theta"].min(), np.median(t["theta"]), t["theta"].max()))

def layout_props(mods):
    rr = [rmin_rmax(x, y) for x, y in mods]
    return dict(modules=len(mods), towers=4 * len(mods), rmin=min(a for a, _ in rr), rmax=max(b for _, b in rr),
                gem5=sum(1 for a, _ in rr if a < GEM5["rmax"]), rows=len(set(round(y, 3) for _, y in mods)))

# ---- optimisation -----------------------------------------------------------------------------------------
def score(mods, xs, ys):
    """Cheap objective: fraction of sample points at the stack mid-plane (PHENIX loop depth, default) inside a module face."""
    za, zb = stack_z(dfront("phenix")); zm = 0.5 * (za + zb); L = Z_FRONT - TARGETS["SIDIS He3"]
    f = (zm - TARGETS["SIDIS He3"]) / L
    px, py = xs * f, ys * f
    a = np.array(mods)
    inx = np.abs(px[:, None] - a[None, :, 0]) <= HF
    iny = np.abs(py[:, None] - a[None, :, 1]) <= HF
    return (inx & iny).any(1).mean()

def best_grid(xs, ys, step=0.4):
    best = None
    for x0 in np.arange(0, PM, step):
        for y0 in np.arange(0, PM, step):
            mods = layout_grid(x0, y0)
            if len(mods) > STOCK:
                continue
            s = score(mods, xs, ys)
            if best is None or s > best[0] + 1e-9 or (abs(s - best[0]) < 1e-9 and len(mods) < len(best[3])):
                best = (s, x0, y0, mods)
    return best

def best_rows_offset(xs, ys, step=0.1):
    best = None
    for y0 in np.arange(0, PM, step):
        mods = layout_rows(y0)
        if len(mods) > STOCK:
            continue
        s = score(mods, xs, ys)
        if best is None or s > best[0] + 1e-9:
            best = (s, y0, mods)
    return best

def candidates():
    xs, ys = sample_tracks(4000, seed=7)
    g = best_grid(xs, ys)
    r = best_rows_offset(xs, ys)
    sym = baseline_L2()
    return {"L1": (g[3], f"grid offset x0={g[1]:.2f}, y0={g[2]:.2f} cm"),
            "L2": (sym, f"rows mirror-symmetric about y=0 (a row centred on y=0), runs centred")}, \
           dict(grid=g, rows_best=r, rows_sym_score=score(sym, xs, ys))

# ---- main -------------------------------------------------------------------------------------------------
def main():
    out = sys.argv[1] if len(sys.argv) > 1 else "layout"
    os.makedirs(out, exist_ok=True)
    cands, info = candidates()
    print(f"L1 grid: {cands['L1'][1]}, {len(cands['L1'][0])} modules, score {info['grid'][0]:.4f}")
    print(f"L2 rows: symmetric score {info['rows_sym_score']:.4f}; offset-scan best y0={info['rows_best'][1]:.2f} "
          f"score {info['rows_best'][0]:.4f} ({len(info['rows_best'][2])} modules)")
    xf, yf = sample_tracks(100000, seed=11)
    rows = []
    for name, (mods, desc) in cands.items():
        with open(os.path.join(out, f"{name}_modules.csv"), "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["module", "x_cm", "y_cm", "r_centre_cm", "r_inner_edge_cm", "r_outer_corner_cm"])
            for i, (x, y) in enumerate(sorted(mods, key=lambda p: (-p[1], p[0]))):
                a, b = rmin_rmax(x, y)
                w.writerow([i, f"{x:.3f}", f"{y:.3f}", f"{math.hypot(x, y):.3f}", f"{a:.3f}", f"{b:.3f}"])
        m = raster(mods)
        p = layout_props(mods)
        for loop in ("phenix", "star"):
            for tname, zt in TARGETS.items():
                t = track_metrics(m, zt, xf, yf, stack_z(dfront(loop)))
                rows.append(dict(layout=name, case=LOOP_LABEL[loop], tname=tname, **p, **metrics(t, xf, yf)))
    he3 = TARGETS["SIDIS He3"]
    mideal = annulus_mask(R_IN, R_CORNER)
    for loop in ("phenix", "star"):
        t = track_metrics(mideal, he3, xf, yf, stack_z(dfront(loop)))
        rows.append(dict(layout=f"ideal annulus {R_IN:.0f}-{R_CORNER:.0f}", case=LOOP_LABEL[loop], tname="SIDIS He3",
                         modules=0, towers=0, rmin=R_IN, rmax=R_CORNER, gem5=0, rows=0, **metrics(t, xf, yf)))
    t = track_metrics(annulus_mask(*OLD_R), he3, xf, yf, OLD_Z, OLD_X0EFF)
    rows.append(dict(layout="old LAEC (83-137)", case="-", tname="SIDIS He3", modules=0, towers=0, rmin=OLD_R[0],
                     rmax=OLD_R[1], gem5=0, rows=0, **metrics(t, xf, yf)))
    # dead-depth scan (L2 and ideal)
    mL2 = raster(cands["L2"][0])
    scan = []
    for d in (0.0, 2.1, 5.0, 10.0, 14.5, 18.97):
        a = metrics(track_metrics(mL2, he3, xf, yf, stack_z(d)), xf, yf)
        b = metrics(track_metrics(mideal, he3, xf, yf, stack_z(d)), xf, yf)
        scan.append((d, a, b))
    with open(os.path.join(out, "summary.md"), "w") as fh:
        fh.write("# LAEC layout summary (made by layout_study.py)\n\n")
        fh.write(f"- Tower {TOW} cm + {CLR} cm clearance (pitch {PT:.3f}); module pitch {PM:.3f} cm; stack {STACK:.3f} cm "
                 f"= {X0_STACK:.2f} X0 (X0eff {X0_EFF:.3f} cm).\n"
                 f"- Fibre-loop end upstream; front z = {Z_FRONT} cm. Tower length {depth('phenix'):.1f} cm (PHENIX drawing) or "
                 f"{depth('star'):.1f} cm (STAR box).\n"
                 f"- Envelope: module inner edge R >= {R_IN} (guidance), outer corner R <= {R_CORNER} (cryostat {R_CRYO}).\n"
                 f"- Tracks: straight, from the target centre, uniform in area over R {R_ACC[0]:.0f}-{R_ACC[1]:.0f} at "
                 f"z = {Z_FRONT} (100k).\n\n")
        fh.write("| layout | loop end | target | modules | rows | R inner-outer | theta min/med/max | miss | miss R "
                 f"{R_ACC[0]+10:.0f}-{R_ACC[1]-10:.0f} | < 10 X0 | < 16 X0 | contained 1 R_M | modules at R<99 |\n|"
                 + "---|" * 13 + "\n")
        for s in rows:
            fh.write(f"| {s['layout']} | {s['case']} | {s['tname']} | {s['modules']} | {s['rows']} | "
                     f"{s['rmin']:.1f}-{s['rmax']:.1f} | {s['th'][0]:.1f}/{s['th'][1]:.1f}/{s['th'][2]:.1f} | "
                     f"{100*s['miss']:.1f} % | {100*s['miss_core']:.1f} % | {100*s['lt10']:.1f} % | {100*s['lt16']:.1f} % | "
                     f"{100*s['cont1']:.1f} % | {s['gem5']} |\n")
        fh.write("\n## Dead depth in front of the stack (SIDIS He3)\n\n| d (cm) | L2 miss | L2 < 16 X0 | L2 contained | "
                 "ideal miss | ideal < 16 X0 |\n|---|---|---|---|---|---|\n")
        for d, a, b in scan:
            fh.write(f"| {d:.2f} | {100*a['miss']:.1f} % | {100*a['lt16']:.1f} % | {100*a['cont1']:.1f} % | "
                     f"{100*b['miss']:.1f} % | {100*b['lt16']:.1f} % |\n")
        fh.write("\n## L2 row offset (SIDIS He3)\n\n| row offset y0 | symmetric | modules | loop PHENIX: miss | < 16 X0 | "
                 "contained | STAR box: miss | < 16 X0 |\n|---|---|---|---|---|---|---|---|\n")
        for y0, sym_ in ((0.0, "yes (baseline)"), (PM / 2, "yes"), (round(info["rows_best"][1], 2), "no (scan optimum)")):
            mods = layout_rows(y0); mm = raster(mods)
            a = metrics(track_metrics(mm, he3, xf, yf, stack_z(dfront("phenix"))), xf, yf)
            b = metrics(track_metrics(mm, he3, xf, yf, stack_z(dfront("star"))), xf, yf)
            fh.write(f"| {y0:.2f} | {sym_} | {len(mods)} | {100*a['miss']:.1f} % | {100*a['lt16']:.1f} % | "
                     f"{100*a['cont1']:.1f} % | {100*b['miss']:.1f} % | {100*b['lt16']:.1f} % |\n")
        fh.write(f"\nGEM 5 front z = {GEM5['z']-GEM5['halfdz']:.2f} cm (R < {GEM5['rmax']}): tower back at "
                 f"z = {Z_FRONT+depth('phenix'):.2f} (PHENIX drawing) / {Z_FRONT+depth('star'):.2f} (STAR box).\n")
        fh.write("\nLayouts:\n\n")
        for name, (mods, desc) in cands.items():
            fh.write(f"- {name}: {desc}; {len(mods)} modules ({4*len(mods)} towers) of {STOCK}\n")
    print(open(os.path.join(out, "summary.md")).read())

if __name__ == "__main__":
    main()
