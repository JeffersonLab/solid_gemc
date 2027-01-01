#!/usr/bin/env python3
"""Phase 3: numbers for the GEMC geometry, written as GEMC TEXT parameters
solid_sphenix_emcal__parameters_<variation>.txt (read by solid_sphenix_emcal.pl), plus a sector map CSV.

Usage (host python3 with numpy, from this folder):
  python3 -I gemc_tables.py sector     one z > 0 sector (box + 96 blocks) at its place in the sPHENIX frame
                                       (sPHENIX IP at the origin): sPHENIX comparisons, single-sector tests
  python3 -I gemc_tables.py P1back P2back P3back
                                       PVDIS layouts, real box, readout back (layout/pvdis/<P>_readoutback_pw_boxreal_pieces.csv),
                                       placed at the SIDIS FA EC position (box fronts at z = 439.182 cm: the layout + 107 cm)
                                       inside an air mother volume that follows the outline (user, 2026-12-21). Readout front
                                       and the PVDIS position are gcard options on the mother (simulation.md, "Usage").

Volume tree written by solid_sphenix_emcal.pl (all numbers come from here; lengths cm, angles rad):
  mother (P* variations; G4_AIR) = union of one envelope per sector (the sector box G4Trap, each half-length + 1 mm),
    started from a tiny anchor G4GenericTrap whose frame is on the beam axis at the middle of the box z range (zc), so a
    gcard rotation of the mother turns the EC about the vertical axis through the beam axis. Placed in root at (0, 0, zc).
  sector box (SS310, real footprint, decision 13)  copy no = sector id 1..64     two originals: z > 0 side (p), mirror (m)
    inner air volume (box shrunk by the wall)
      block (W/epoxy G4Trap)                        copy no = block 1..96 = 4*(row-1) + phi + 1   (row 1..24 from eta = 0)
        fiber clad (PMMA) + core (polystyrene)      clad copy no = 10000*tower + sPHENIX fiber id (tower 1..4)
The z > 0 sector original has 24 fiber-filled block originals (phi 0 of each row); its other 72 blocks are copies, and
all 96 blocks of the z < 0 sector original are copies of those 24, turned 180 deg about the block axis (the z < 0
block is the z > 0 one turned around, as in sPHENIX; option 2, user 2026-12-21). Tower numbers follow the z > 0 block
frame, so in z < 0 blocks tower t sits where the earlier per-half construction put tower 5 - t.
Hit id (solid_sphenix_emcal hit process) = 10000*sector + 10*block + tower.

GEMC rotation "a b c": M = Rz(c) Ry(b) Rx(a), used as a frame (passive) rotation, so a volume placed with active
rotation R gets M = R^T (prototype/spacal_proto3: active Rx(t) -> "-t 0 0", checked there with geantinos).
"""
import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layout_study as ls  # noqa: E402

DET = 'solid_sphenix_emcal'
BLOCKS = 'module/sphenix_sector_pair_blocks.csv'
FIBER_CORE_D = 0.044       # cm, XML fiber_core_diameter
FIBER_CLAD_T = 0.0015      # cm, XML fiber_clading_thickness
MODEL = [  # hit-process constants (not in the sPHENIX XML)
    ('sphenix_emcal_birks_kB', 0.07943, 'counts', 'Birks kB in mm/MeV: sPHENIX (Geant4 10.7 G4EmSaturation, G4_POLYSTYRENE)'),
    ('sphenix_emcal_time_min', 0, 'ns', 'start of the sPHENIX cell timing window'),
    ('sphenix_emcal_time_max', 60, 'ns', 'end of the sPHENIX cell timing window'),
]
TRAP = ('pDz', 'pTheta', 'pPhi', 'pDy1', 'pDx1', 'pDx2', 'pAlp1', 'pDy2', 'pDx3', 'pDx4', 'pAlp2')
SIDIS_SHIFT = ls.SETUPS['SIDIS'][1] - ls.SETUPS['PVDIS'][1]   # 107.0 cm: PVDIS layout -> SIDIS FA EC position (user, 2026-12-21)
BOX_SHRINK = {'P3back': 2e-4}   # cm off every box half-length: P3's arcs keep the native sPHENIX spacing, where neighbouring
                                # boxes share a wall plane (layout clearance 0); the tables' rounding then made Geant4 find
                                # 0.06-0.24 um overlaps (study/ec_fa_sphenix run 20261222-063802-1fc5c9). 2 um is ~8x that.
ENV_MARGIN = 0.1            # cm, added to every half-length of a sector box to make its envelope in the mother
ANCHOR_HALF = 0.1           # cm, half-size of the anchor (x, y and z)
FLOOR_Y = -300.0            # cm, hall floor below the beamline (user, 2026-12-21): nothing below it
NOSE_R = 85.0               # cm, magnet endcap nose cone outer radius at z >= 416 cm (magnet_moved v4); the beamline is inside
TRAP_FACES = ((0, 1, 3, 2), (4, 5, 7, 6), (0, 1, 5, 4), (2, 3, 7, 6), (0, 2, 6, 4), (1, 3, 7, 5))


def kabsch(src, dst):
    """rigid (R, t) with dst ~ src @ R.T + t; returns R, t and the max residual"""
    cs, cd = src.mean(0), dst.mean(0)
    U, _, Vt = np.linalg.svd((src - cs).T @ (dst - cd))
    D = np.diag([1, 1, np.sign(np.linalg.det(Vt.T @ U.T))])
    R = Vt.T @ D @ U.T
    t = cd - R @ cs
    return R, t, np.abs(src @ R.T + t - dst).max()


def gemc_angles(R):
    """active rotation R -> GEMC 'a b c' (M = R^T = Rz(c) Ry(b) Rx(a))"""
    M = R.T
    if abs(M[2, 0]) > 1 - 1e-10:                   # gimbal lock (b = -+90 deg): take c = 0
        b = -math.copysign(math.pi / 2, M[2, 0])
        a, c = math.atan2(-M[1, 2], M[1, 1]), 0.0
    else:
        b = -math.asin(M[2, 0])
        a = math.atan2(M[2, 1], M[2, 2])
        c = math.atan2(M[1, 0], M[0, 0])
    Mr = rz(c) @ ls.rot_y(b) @ ls.rot_x(a)
    # 1e-8: R fitted to the rounded pieces table (P3 arcs) is orthonormal to ~1e-9; at gimbal lock (P3's sideways
    # sectors) the dropped entries are ~2e-9 (6 nm at 3 m)
    assert np.abs(Mr - M).max() < 1e-8, (M, Mr)
    return a, b, c


def rz(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def trap_of_section(xy, z0, z1):
    """right prism with trapezoid cross-section (G4Trap order: x lo y lo, x hi y lo, x lo y hi, x hi y hi) ->
    (G4Trap params dict, centre in the parent frame)"""
    (bl, y0), (br, _), (tl, y1), (tr, _) = xy
    dy, dx1, dx2 = (y1 - y0) / 2, (br - bl) / 2, (tr - tl) / 2
    xcb, xct = (bl + br) / 2, (tl + tr) / 2
    alp = math.atan((xct - xcb) / (2 * dy))
    p = dict(pDz=(z1 - z0) / 2, pTheta=0.0, pPhi=0.0, pDy1=dy, pDx1=dx1, pDx2=dx2, pAlp1=alp,
             pDy2=dy, pDx3=dx1, pDx4=dx2, pAlp2=alp)
    return p, np.array([(xcb + xct) / 2, (y0 + y1) / 2, (z0 + z1) / 2])


def box_sections(side):
    """real sector box (layout_study.box_solid 'real') and its inner volume (shrunk by the wall), sPHENIX frame"""
    B = ls.box_solid('real', side)
    xy = [tuple(v[:2]) for v in B[:4]]
    z0, z1 = sorted((B[0, 2], B[4, 2]))
    w = ls.BOX_WALL
    (bl, y0), (br, _), (tl, y1), (tr, _) = xy

    def x_at(xa, ya, xb, yb, y, shift):        # side line through a, b moved by `shift` along its +x normal
        n = np.array([yb - ya, -(xb - xa)])
        n /= np.linalg.norm(n) * np.sign(n[0])
        return xa + (xb - xa) * (y - ya) / (yb - ya) + shift / n[0]
    yi0, yi1 = y0 + w, y1 - w
    inner = [(x_at(bl, y0, tl, y1, yi0, +w), yi0), (x_at(br, y0, tr, y1, yi0, -w), yi0),
             (x_at(bl, y0, tl, y1, yi1, +w), yi1), (x_at(br, y0, tr, y1, yi1, -w), yi1)]
    return (xy, z0, z1), (inner, z0 + w, z1 - w)


def inside_trap(pts, xy, z0, z1):
    """min signed distance (cm) of points to the faces of a right trapezoid prism (positive = inside)"""
    (bl, y0), (br, _), (tl, y1), (tr, _) = xy
    d = [pts[:, 1] - y0, y1 - pts[:, 1], pts[:, 2] - z0, z1 - pts[:, 2]]
    for (xa, xb), sgn in (((bl, tl), 1), ((br, tr), -1)):
        n = np.array([y1 - y0, -(xb - xa)])
        n /= np.linalg.norm(n)
        d.append(sgn * ((pts[:, 0] - xa) * n[0] + (pts[:, 1] - y0) * n[1]) * np.sign(n[0]))
    return min(x.min() for x in d)


def sector_blocks(rows, side):
    """24 rows x 4 phi blocks of one sector: (row, phi, params, R, t) in the sPHENIX frame"""
    out = []
    for r in rows:
        e = int(r['eta_row'])
        if (e > 100) != (side > 0):
            continue
        row = e - 100 if side > 0 else 100 - e
        prm = {k: float(r[k]) for k in TRAP}
        loc = ls_trap_vertices(prm)
        V = np.array([[float(r[f'v{i}{c}']) for c in 'xyz'] for i in range(8)])
        R, t, res = kabsch(loc, V)
        assert res < 1e-5 and np.linalg.det(R) > 0, (e, res)
        out.append(dict(row=row, phi=int(r['phi_bin']), prm=prm, R=R, t=t, V=V,
                        nfx=int(float(r['nfx'])), nfy=int(float(r['nfy'])), skin=float(r['skin'])))
    assert len(out) == 96
    return sorted(out, key=lambda b: (b['row'], b['phi']))


def ls_trap_vertices(p):
    import sphenix_emcal_geom as sg
    return sg.trap_vertices(*[p[k] for k in TRAP])


def inside_convex(pts, V):
    """min signed distance (cm) of points to the 6 face planes of a G4Trap given by its 8 vertices (positive = inside)"""
    c = V.mean(0)
    d = []
    for f in TRAP_FACES:
        a, b, e = V[f[0]], V[f[1]], V[f[2]]
        n = np.cross(b - a, e - a)
        n /= np.linalg.norm(n)
        if np.dot(c - a, n) < 0:
            n = -n
        d.append((pts - a) @ n)
        assert np.abs((V[list(f)] - a) @ n).max() < 1e-6, 'non-planar face'
    return min(x.min() for x in d)


RZ180 = np.diag([-1.0, -1.0, 1.0])


def planar(prm):
    """block G4Trap numbers as built: pDx4 made planar (G4Trap planarity, as spacal_proto3)"""
    p = dict(prm)
    p['pDx4'] = p['pDx3'] + (p['pDx2'] - p['pDx1']) * p['pDy2'] / p['pDy1']
    return p


def fmt(v):
    return f'{v:.15g}'


def mother_tables(smap, frames, put):
    """P* variations: shift the layout to the SIDIS position, then the mother: centre zc (middle of the box z range),
    envelopes (box + ENV_MARGIN), anchor inside sector 1. Moves s['pos'] to the lab frame at the SIDIS position and
    returns zc; the caller writes sector positions relative to (0, 0, zc)."""
    shift = np.array([0.0, 0.0, SIDIS_SHIFT])
    boxes = {}
    for sd, tag in ((1, 'p'), (-1, 'm')):
        (oxy, oz0, oz1), _ = box_sections(sd)
        bp, bc = trap_of_section(oxy, oz0, oz1)
        ep = dict(bp)
        for k in ('pDz', 'pDy1', 'pDx1', 'pDx2', 'pDy2', 'pDx3', 'pDx4'):
            ep[k] = bp[k] + ENV_MARGIN
        Vb, Ve = ls_trap_vertices(bp) + bc, ls_trap_vertices(ep) + bc
        assert np.abs(np.sort(Vb, 0) - np.sort(ls.box_solid('real', sd), 0)).max() < 1e-6
        for k in TRAP:
            put(f'env{tag}_{k}', ep[k], 'cm' if k[1] == 'D' else 'rad', f'sector envelope ({tag}): box G4Trap + {ENV_MARGIN} cm')
        boxes[sd] = (Vb, Ve)
    allb = []
    for s in smap:
        s['pos'] = s['pos'] + shift
        Vb, Ve = boxes[s['side']]
        s['Vb'] = Vb @ s['R'].T + s['t'] + shift
        s['Ve'] = Ve @ s['R'].T + s['t'] + shift
        m = inside_convex(s['Vb'], s['Ve'])
        assert m > 0.05, m
        allb.append(s['Vb'])
    allb = np.concatenate(allb)
    z0, z1 = allb[:, 2].min(), allb[:, 2].max()
    zc = (z0 + z1) / 2
    rmin = min(np.hypot(*s['Ve'][:, :2].T).min() for s in smap)
    ymin = min(s['Ve'][:, 1].min() for s in smap)
    assert rmin > NOSE_R + 1, rmin        # corners only; the box faces are flat, so an edge can come closer: printed below
    assert ymin > FLOOR_Y + 1, ymin
    # the closest approach of any envelope to the beam axis (sampled faces), for the record
    rs = []
    for s in smap:
        V = s['Ve']
        for f in TRAP_FACES:
            q = V[list(f)]
            for u in np.linspace(0, 1, 21):
                for w in np.linspace(0, 1, 21):
                    pnt = (q[0] * (1 - u) + q[1] * u) * (1 - w) + (q[3] * (1 - u) + q[2] * u) * w
                    rs.append(math.hypot(pnt[0], pnt[1]))
    print(f'mother: box z {z0:.3f}-{z1:.3f} cm, zc {zc:.3f}; envelopes: min R {min(rs):.2f} cm (nose cone {NOSE_R}), '
          f'min y {ymin:.2f} cm (floor {FLOOR_Y}), max |x|,|y| {max(np.abs(s["Ve"][:, :2]).max() for s in smap):.2f} cm')
    assert min(rs) > NOSE_R + 1
    # anchor: a tiny G4GenericTrap with its frame at (0, 0, zc), around sector 1's box centre, inside its box
    s1 = smap[0]
    ax, ay = s1['pos'][0], s1['pos'][1]
    a = ANCHOR_HALF
    corners = np.array([[ax + dx, ay + dy, zc + dz] for dz in (-a, a) for dx, dy in ((-a, -a), (-a, a), (a, a), (a, -a))])
    m = inside_convex(corners, s1['Vb'])
    assert m > 0.05, m
    put('mother_z', zc, 'cm', 'mother placement in root (x = y = 0, no rotation); its frame origin for gcard rotations')
    put('mother_zshift', SIDIS_SHIFT, 'cm', 'layout z shift: PVDIS layout -> SIDIS FA EC position')
    put('anchor_x', ax, 'cm', 'anchor centre x in the mother frame (inside sector 1)')
    put('anchor_y', ay, 'cm', 'anchor centre y in the mother frame (inside sector 1)')
    put('anchor_half', a, 'cm', 'anchor half-size (x, y, z)')
    print(f'anchor at ({ax:.2f}, {ay:.2f}) cm, {m:.2f} cm inside sector 1')
    return zc


def main(var):
    rows = list(csv.DictReader(open(BLOCKS)))
    P = []                       # (name, value, unit, description)

    def put(name, val, unit='counts', desc=''):
        P.append((name, val, unit, desc))
    for n, v, u, d in MODEL:
        put(n, v, u, d)
    put('fiber_core_r', FIBER_CORE_D / 2, 'cm', 'fiber core radius (XML fiber_core_diameter / 2)')
    put('fiber_outer_r', FIBER_CORE_D / 2 + FIBER_CLAD_T, 'cm', 'fiber outer radius (core + cladding)')
    put('box_wall', ls.BOX_WALL, 'cm', 'SS310 sector box wall (XML sidewall_thickness)')
    frames = {}
    maxdv = [0.0]
    for sd, tag in ((1, 'p'), (-1, 'm')):
        (oxy, oz0, oz1), (ixy, iz0, iz1) = box_sections(sd)
        bp, bc = trap_of_section(oxy, oz0, oz1)
        ip, ic = trap_of_section(ixy, iz0, iz1)
        shr = BOX_SHRINK.get(var, 0.0)
        for k in TRAP:
            v = bp[k] - (shr if k[1] == 'D' else 0.0)
            put(f'box{tag}_{k}', v, 'cm' if k[1] == 'D' else 'rad',
                f'sector box ({tag}) G4Trap' + (f' (every half-length {shr * 1e4:g} um smaller, BOX_SHRINK)' if shr else ''))
            put(f'boxin{tag}_{k}', ip[k], 'cm' if k[1] == 'D' else 'rad', f'sector box inner volume ({tag}) G4Trap')
        for i, c in enumerate('xyz'):
            put(f'boxin{tag}_{c}', ic[i] - bc[i], 'cm', f'inner volume centre in the box frame ({tag})')
        blocks = sector_blocks(rows, sd)
        allv = np.concatenate([b['V'] for b in blocks])
        clr = inside_trap(allv, ixy, iz0, iz1)
        print(f'side {tag}: block corners inside the inner box volume by >= {clr:.4f} cm')
        assert clr > 0.01
        for b in blocks:
            row, phi = b['row'], b['phi']
            key = f'blk{tag}{row:02d}'
            R = b['R']
            if sd < 0:
                # z < 0 blocks are the z > 0 blocks turned 180 deg about the block axis (user, 2026-12-21, option 2):
                # placed as copies of the z > 0 originals, rotation R_m Rz(pi); check the built (planar) solids agree
                pb = next(x for x in frames[1][1] if x['row'] == row and x['phi'] == phi)
                Vp = ls_trap_vertices(planar(pb['prm'])) @ RZ180.T
                Vm = ls_trap_vertices(planar(b['prm']))
                dv = np.abs(np.sort(Vp, 0) - np.sort(Vm, 0)).max()
                assert dv < 5e-5, (row, phi, dv)
                maxdv[0] = max(maxdv[0], dv)
                R = R @ RZ180
            if phi == 0 and sd > 0:
                p = planar(b['prm'])
                for k in TRAP:
                    put(f'{key}_{k}', p[k], 'cm' if k[1] == 'D' else 'rad', f'block row {row} G4Trap (pDx4 planar)')
                    put(f'{key}_fib{k}', b['prm'][k], 'cm' if k[1] == 'D' else 'rad', f'block row {row}, sPHENIX numbers for the fibers')
                put(f'{key}_NFiberX', b['nfx'])
                put(f'{key}_NFiberY', b['nfy'])
                put(f'{key}_skin', b['skin'], 'cm')
            pos = b['t'] - ic                          # block centre in the inner-volume frame (same axes as sPHENIX)
            a, bb, c = gemc_angles(R)
            k2 = f'{key}_f{phi}'
            for i, cc in enumerate('xyz'):
                put(f'{k2}_{cc}', pos[i], 'cm', f'block row {row} phi {phi}: centre in the inner box volume')
            for nm, v in zip('abc', (a, bb, c)):
                put(f'{k2}_r{nm}', v, 'rad', 'GEMC rotation angle')
        frames[sd] = (bc, blocks)
    print(f'z < 0 blocks = z > 0 blocks turned 180 deg: built solids agree to {maxdv[0]:.2e} cm')

    # sector placements
    smap = []
    if var == 'sector':
        bc = frames[1][0]
        smap.append(dict(side=1, pos=bc, ang=(0.0, 0.0, 0.0), arm=0, bar=0))
    else:
        import layout_figs as lf
        ls.SETUP = 'PVDIS'
        ls.ZT, ls.ZF, ls.RMIN, ls.RMAX, ls.ZEND_OLD = ls.SETUPS['PVDIS']
        ls.L = ls.ZF - ls.ZT
        ls.BOX = 'real'
        lf.LAYDIR = 'layout/pvdis'
        lay, side = var[:2], var[2:]
        assert lay in ('P1', 'P2', 'P3') and side == 'back', var + ': readout front is the mother turned in the gcard'
        placed = lf.load_layout(ls.load_blocks(BLOCKS), f'{lay}_readout{side}_pw_boxreal')
        narm = len(placed) // 4
        for i, p in enumerate(placed):
            sd = p.pc.half
            assert p.pc.label == '123456' and sd in (1, -1), p.pc.label
            # the run's blocks, in Piece order (rows of the CSV with these etas, file order)
            erows = [r for r in rows if int(r['eta_row']) in p.pc.etas]
            Vs = np.array([[[float(r[f'v{j}{c}']) for c in 'xyz'] for j in range(8)] for r in erows]).reshape(-1, 3)
            R, t, res = kabsch(Vs, p.V.reshape(-1, 3))
            # 1e-5 cm: the pieces table stores R to 6 decimals; P3's arcs (arbitrary angles) give residuals ~1.5e-6 cm
            assert res < 1e-5 and np.linalg.det(R) > 0, res
            bc = frames[sd][0]
            Bg = ls.box_solid('real', sd) @ R.T + t
            assert np.abs(np.sort(Bg, 0) - np.sort(p.B[0], 0)).max() < 1e-5
            smap.append(dict(side=sd, pos=R @ bc + t, ang=gemc_angles(R), arm=i // narm, bar=i % narm,
                             cx=float(p.t[0]), cy=float(p.t[1]), R=R, t=t))
    zc = 0.0
    if var != 'sector':
        zc = mother_tables(smap, frames, put)
    put('nsector', len(smap))
    for i, s in enumerate(smap, 1):
        put(f'sec{i}_side', s['side'], 'counts', '+1: z > 0 sector (p), -1: mirror (m)')
        for k, cc in enumerate('xyz'):
            put(f'sec{i}_{cc}', s['pos'][k] - (zc if cc == 'z' else 0.0), 'cm',
                'sector box centre' + (' in the mother frame' if var != 'sector' else ''))
        for nm, v in zip('abc', s['ang']):
            put(f'sec{i}_r{nm}', v, 'rad', 'GEMC rotation angle of the sector box')

    fn = f'{DET}__parameters_{var}.txt'
    for v in (var, var + '_nofiber'):          # the nofiber variation (no fibers, overlap checks) needs the same numbers
        with open(f'{DET}__parameters_{v}.txt', 'w') as f:
            for name, val, unit, desc in P:
                f.write('%-34s | %-24s | %-6s | %s | ec_FA_sPHENIX_EMCal | - | gemc_tables.py %s | - | - | -\n'
                        % (name, fmt(val), unit, desc, var))
    with open(f'{DET}__sectors_{var}.csv', 'w') as f:
        w = csv.writer(f)
        w.writerow(['sector', 'side', 'arm', 'bar', 'box_x', 'box_y', 'box_z'])   # lab frame (P*: SIDIS position)
        for i, s in enumerate(smap, 1):
            w.writerow([i, s['side'], s['arm'], s['bar']] + [f'{v:.4f}' for v in s['pos']])
    print(f'wrote {fn} (and _nofiber; {len(P)} parameters, {len(smap)} sectors) and {DET}__sectors_{var}.csv')
    if var != 'sector':
        st = star_tables(var)
        if st:
            star_clearance(st, smap)


STAR_DET = 'solid_sphenix_emcal_star'
STAR_MOD0 = 1000          # corner module k (1..48, row of the star csv) has module number STAR_MOD0 + k: hit ids
                          # 1000*(1000+k) + 10*tower stay clear of the LAEC's modules 1..374 in the shared bank
STAR_MARGIN = 0.1         # cm, mother components around the towers
STAR_MODEL = [            # as ../ec_LA_STAR_FECal (solid_star_fecal__parameters_*.txt, module_spec.md); read only
    ('star_fecal_birks_kB', 0.126, 'counts', 'Birks kB in mm/MeV (polystyrene, Geant3 BIRK2 0.013 g/cm2/MeV as STAR); as ec_LA_STAR_FECal'),
    ('star_fecal_time_min', 0, 'ns', 'start of the per-step time window in the hit process; as ec_LA_STAR_FECal'),
    ('star_fecal_time_max', 100, 'ns', 'end of the per-step time window in the hit process; as ec_LA_STAR_FECal'),
    ('tower_dx', 5.542, 'cm', 'tower face (STAR WcalGeo1 DX); as ec_LA_STAR_FECal'),
    ('tower_pitch', 5.572, 'cm', 'tower pitch = face + clearance 0.03; as ec_LA_STAR_FECal'),
    ('n_layer', 66, 'counts', 'scintillator layers (65 lead plates); as ec_LA_STAR_FECal'),
    ('dz_scint', 0.4, 'cm', 'scintillator tile; as ec_LA_STAR_FECal'),
    ('dz_paper', 0.012, 'cm', 'paper sheet, one on each side of a tile; as ec_LA_STAR_FECal'),
    ('dz_lead', 0.15, 'cm', 'lead plate; as ec_LA_STAR_FECal'),
    ('dz_steel', 0.1, 'cm', 'steel plate at each stack end; as ec_LA_STAR_FECal'),
    ('dz_plastic', 0.5, 'cm', 'plastic plate at each stack end; as ec_LA_STAR_FECal'),
    ('dz_stack', 37.734, 'cm', 'sensitive stack; as ec_LA_STAR_FECal'),
]


def star_tables(var):
    """The STAR FECal modules in the hole corners of P2/P3 (layout/pvdis/<P>_readoutback_pw_boxreal_star.csv) as the
    separate GEMC detector solid_sphenix_emcal_star (2026-12-22): towers as ../ec_LA_STAR_FECal (hit process and bank
    solid_star_fecal), at the SIDIS position (+107 cm) like solid_sphenix_emcal. The modules keep their z for readout
    front (layout_study.turn_layout) and their set is mirror-symmetric in x (asserted: the front table holds the same
    modules), so this one detector serves both; only its z shift goes in the gcard. The tower box (plates + stack,
    38.934 cm) starts at the EC front plane; the 13.9 cm readout space behind it is empty. Returns False if the layout
    has no STAR modules."""
    lay = var[:2]
    fb, ff = (f'layout/pvdis/{lay}_readout{o}_pw_boxreal_star.csv' for o in ('back', 'front'))
    if not os.path.exists(fb):
        return False
    rows = list(csv.DictReader(open(fb)))
    key = lambda r: (round(float(r['cx']), 4), round(float(r['cy']), 4), r['z0'])
    assert sorted(map(key, rows)) == sorted(map(key, csv.DictReader(open(ff)))), 'front STAR set differs from back'
    P = []

    def put(name, val, unit='counts', desc=''):
        P.append((name, val, unit, desc))
    for n, v, u, d in STAR_MODEL:
        put(n, v, u, d)
    d = dict((n, v) for n, v, _, _ in STAR_MODEL)
    dbox = d['dz_stack'] + 2 * (d['dz_steel'] + d['dz_plastic'])
    assert abs(2 * d['tower_dx'] + (d['tower_pitch'] - d['tower_dx']) - ls.STAR_FACE) < 1e-9
    assert abs(2 * d['tower_pitch'] - ls.STAR_PITCH) < 1e-9 and abs(d['dz_stack'] - ls.STAR_STACK) < 1e-9
    assert abs(d['dz_steel'] + d['dz_plastic'] - ls.STAR_PLATE) < 1e-9
    z0 = {float(r['z0']) for r in rows}
    assert len(z0) == 1
    zf = z0.pop() + SIDIS_SHIFT
    for r in rows:
        assert abs(float(r['s0']) + SIDIS_SHIFT - (zf + ls.STAR_PLATE)) < 1e-3     # stack starts after the front plates
    put('z_front', zf, 'cm', 'tower box front (upstream plates) = EC front plane, SIDIS position')
    put('dz_box', dbox, 'cm', 'tower box: stack + plates at both ends')
    put('mod_number0', STAR_MOD0, 'counts', 'module number = mod_number0 + k (k = row of the star csv); id = 1000*module + 10*tower')
    put('nmodule', len(rows))
    xy = np.array([[float(r['cx']), float(r['cy'])] for r in rows])
    for k, (x, y) in enumerate(xy, 1):
        put(f'mod{k}_x', x, 'cm', f'corner module {k} centre x (corner {rows[k - 1]["corner"]})')
        put(f'mod{k}_y', y, 'cm', f'corner module {k} centre y')
    # mother: per corner two rectangles of whole modules (cells (i, j) from the corner tip: min(i, j) <= 1)
    h = ls.STAR_FACE / 2 + STAR_MARGIN
    comps = []
    for c in sorted({int(r['corner']) for r in rows}):
        a = -c * math.pi / 2
        R = np.array([[math.cos(a), -math.sin(a)], [math.sin(a), math.cos(a)]])
        q = np.array([R @ v for v, r in zip(xy, rows) if int(r['corner']) == c])        # turned into corner 0
        c0 = q[:, 0].max()
        assert abs(q[:, 1].max() - c0) < 1e-6
        ij = np.rint((c0 - q) / ls.STAR_PITCH).astype(int)
        assert np.abs(c0 - q - ij * ls.STAR_PITCH).max() < 1e-3
        cells = set(map(tuple, ij))
        for sel in (ij[:, 0] <= 1, (ij[:, 1] <= 1) & (ij[:, 0] >= 2)):
            g = q[sel]
            lo, hi = g.min(0) - h, g.max(0) + h
            n = np.rint((hi - lo - 2 * h) / ls.STAR_PITCH).astype(int) + 1
            assert sel.sum() == n[0] * n[1], (sel.sum(), n)              # the rectangle holds only modules
            ctr = R.T @ ((lo + hi) / 2)
            hw = np.abs(R.T @ ((hi - lo) / 2))
            comps.append((ctr, hw))
        assert len(cells) == len(q)
    zc = zf + dbox / 2
    put('ncomp', len(comps), 'counts', 'mother components (air boxes; the mother is their union, placed at component 1)')
    put('mother_x', comps[0][0][0], 'cm', 'mother placement in root = component 1 centre')
    put('mother_y', comps[0][0][1], 'cm', '')
    put('mother_z', zc, 'cm', 'mother placement in root (z centre of the tower boxes, SIDIS position)')
    put('mother_dz', dbox / 2 + STAR_MARGIN, 'cm', 'mother half-length in z')
    for i, (ctr, hw) in enumerate(comps, 1):
        put(f'comp{i}_x', ctr[0], 'cm', f'mother component {i} centre (lab)')
        put(f'comp{i}_y', ctr[1], 'cm', '')
        put(f'comp{i}_dx', hw[0], 'cm', f'mother component {i} half-size')
        put(f'comp{i}_dy', hw[1], 'cm', '')
    # every tower inside the union, and the union clear of the sector boxes (reads the sPHENIX tables of this variation)
    for x, y in xy:
        for dx in (-1, 1):
            for dy in (-1, 1):
                px, py = x + dx * ls.STAR_FACE / 2, y + dy * ls.STAR_FACE / 2
                assert any(abs(px - c[0]) <= w[0] - STAR_MARGIN + 1e-6 and abs(py - c[1]) <= w[1] - STAR_MARGIN + 1e-6
                           for c, w in comps), (x, y)
    with open(f'{STAR_DET}__parameters_{var}.txt', 'w') as f:      # no fibers here: no _nofiber variation
        for name, val, unit, desc in P:
            f.write('%-24s | %-24s | %-6s | %s | ec_FA_sPHENIX_EMCal | - | gemc_tables.py %s | - | - | -\n'
                    % (name, fmt(val), unit, desc or '-', var))
    print(f'wrote {STAR_DET}__parameters_{var}.txt: {len(rows)} modules, {len(comps)} mother components, '
          f'tower boxes z {zf:.3f}-{zf + dbox:.3f} cm')
    return comps, zf, dbox



def star_clearance(st, smap):
    """the STAR mother components (air boxes) against the sector envelopes of solid_sphenix_emcal's mother: both are
    volumes in root, so they must not touch, for readout back and for readout front (the sPHENIX mother turned 180 deg
    about the vertical axis through its centre, as the gcard does; the STAR detector stays)."""
    comps, zf, dbox = st
    z0, z1 = zf - STAR_MARGIN, zf + dbox + STAR_MARGIN
    C = np.array([[[c[0] + sx * w[0], c[1] + sy * w[1], z] for z in (z0, z1) for sx, sy in ((-1, -1), (1, -1), (-1, 1), (1, 1))]
                  for c, w in comps])
    E = np.array([s_['Ve'] for s_ in smap])
    allb = np.concatenate([s_['Vb'] for s_ in smap])
    zc = (allb[:, 2].min() + allb[:, 2].max()) / 2
    Et = E * np.array([-1.0, 1.0, -1.0]) + np.array([0.0, 0.0, 2 * zc])
    out = []
    for tag, EE in (('back', E), ('front', Et)):
        cl = min(ls.separation(np.repeat(c[None], len(EE), 0), EE).min() for c in C)
        assert cl > 0.05, (tag, cl)
        out.append(f'{tag} {cl:.3f}')
    print('STAR mother components vs sector envelopes (cm): ' + ', '.join(out))


if __name__ == '__main__':
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    for v in sys.argv[1:] or ['sector']:
        main(v)
