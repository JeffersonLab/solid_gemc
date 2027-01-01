#!/usr/bin/env python3
"""Phase 2 layout feasibility: sPHENIX EMCal sector runs arranged as the SoLID forward-angle EC (SIDIS, PVDIS).

Usage:
  python3 -I layout_study.py module/sphenix_sector_pair_blocks.csv module/ validate
  python3 -I layout_study.py module/sphenix_sector_pair_blocks.csv <outdir>/ S1 S2chexr --tol 30 [--readout back|front]
  python3 -I layout_study.py module/sphenix_sector_pair_blocks.csv layout/pvdis/ P2 --setup PVDIS   (several layouts in one call -> one combined summary)

Unit placed = a rigid piece: 4 eta rows x 4 phi blocks of one sPHENIX sector, cut at the slide-p6 lines.
Piece k (1..6) = eta rows 4k-3..4k counted from the eta = 0 end of the sector. Light guides (LG) stay glued.

Readout side (--readout, PLAN.md decision 7; old name A = front; the old B, bars reversed, was dropped 2026-12-18)
  back     LG + SiPM at the back, downstream (default, user 2026-12-18): the 'front' layout turned 180 deg about the
           vertical axis as a whole. Piece 1 stays at the hole; the block axes (and the 9 deg azimuthal tilt) now lean
           against the tracks. File tag 'readoutback'.
  front    LG + SiPM end at the front, facing the target: the native sPHENIX orientation (TDR 3.2: read out at the
           inner radius). Block axes open outward with the tracks. File tag 'readoutfront'.

SoLID frame: z = beam, target centre at z = ZT; the layout's upstream-most point (LG or block) is at z = ZF.
sPHENIX -> SoLID piece frame (readout front): X = z_s, Y = x_s, Z = y_s. The z_s < 0 sector is the mirror image of
the z_s > 0 one; a 180 deg turn about the beam axis flips the sign of the 9 deg azimuthal tilt. Of these four
variants, each quadrant gets the one whose eta tilt opens outward in X and whose azimuthal tilt has the sign of
the track's Y angle (readout front), or the opposite one (readout back).

Layouts: rigid uncut runs of sectors at native block spacing, no re-aiming (see build_slide, build_pinwheel).
Every run and bar is pushed toward its neighbour until a convex-solid clearance test (separating axes, block
and LG frustum) reports clearance = GAP, so wedge-shaped blocks may nest.
  S1, S2<flags>  slide p9 pattern: horizontal bars (S2 flags: build_slide). PVDIS S1 = flags nv (no cuts +
                 corner columns turned 90 deg).
  P1, P2         pinwheel of whole sectors (round hole / square hole), PVDIS.
  P3             pinwheel with a square hole whose arms are two quarter-arcs of the sPHENIX barrel each, PVDIS
                 (build_quarter_pinwheel).
--tol T           : S layouts: a run may end at most T cm beyond the outer circle.
--gap G           : clearance between pieces and between bars (cm, default 0.5; sPHENIX blocks: 0.038).
--setup SIDIS|PVDIS : target, old FA EC front and annulus (SETUPS); write PVDIS outputs to layout/pvdis/.
--rphys R         : hard limit on the physical radius of blocks / LG / boxes (default off; magnet endcap iron at 270 cm).
--box real|sim|none : place the sector box with every whole sector (decision 13); clearance GAP is then box to box.

Metrics: straight rays from the target centre (no field, no target length), block absorber only, homogenized X0.
"""
import csv
import math
import os
import re
import sys

import numpy as np

ZT = -350.0          # SIDIS target centre (cm)
ZF = 439.182         # old FA EC front surface (front of the Pb shield)
RMIN, RMAX = 95.0, 220.0
ZEND_OLD = 489.698   # old shower back face
X0 = 0.698           # homogenized W/epoxy + 18.6 % fiber (cm), module_spec.md
GAP = 0.5            # clearance between pieces / bars (cm)
TOL = 6.0            # S1: a run may end at most TOL cm beyond the outer circle (old EC overshoot ~ 6 cm)
READOUT = 7.5 - 2.54  # readout front: readout space (TDR 7.5 cm: LG + SiPM boards + cables) beyond the LG tips;
                      # the layout's LG tips sit at ZF + READOUT so the readout space starts at the old EC front (decision 10)
FAN = 6.0            # S2 'f': mean block axis of a bar this many deg off the track in Y (> 5.6 deg wedge half-angle)
NSTOCK = 32          # pieces of each (type, sector side) available: 32 sector pairs
L = ZF - ZT
SETUP = 'SIDIS'
RPHYS = math.inf     # --rphys R: hard limit on the physical radius of any block or LG corner (off by default).
                     # Magnet endcap cylinder inner R is 270 cm (magnet_moved v4, z 209-530 cm, both setups): use 268.
# --setup: target centre, old FA EC front (front of its Pb shield), annulus, old shower back face
SETUPS = {'SIDIS': (-350.0, 439.182, 95.0, 220.0, 489.698),
          'PVDIS': (10.0, 332.182, 100.0, 250.0, 382.698)}   # PVDIS: user's rough envelope R 100..250 (old EC 100..265)


def sim_box_section():
    """Sector box of the sPHENIX simulation (PHG4FullProjTiltedSpacalDetector::Construct_AzimuthalSeg, config 5) in the
    sPHENIX frame: cross-section polygon (x_s, y_s), ccw from the inner -x corner. Radius 93.5 and thickness 20.5 cm
    are set by G4_CEmc_Spacal.C; the box is tilted 9 deg with the blocks. Its z range per sector is BOX_SIM_Z."""
    nsec, tilt, r0, th = 32, -0.15707963267948966, 93.5, 20.5
    hcb = (r0 + th) * math.tan(math.pi / nsec) + abs(th * 0.5 * math.tan(tilt))
    r1 = math.sqrt((r0 + th) ** 2 - hcb ** 2)
    depth = r1 - r0
    hhw = 0.5 * (r0 + r1) * math.tan(math.pi / nsec)
    w1 = math.tan(tilt - math.pi / nsec) * depth * 0.5
    w2 = math.tan(tilt + math.pi / nsec) * depth * 0.5
    cadj, ihw, ohw = 0.5 * (w1 + w2), hhw + 0.5 * (w1 - w2), hhw + 0.5 * (w2 - w1)
    return np.array([[cadj - ihw, r0], [cadj + ihw, r0], [-cadj + ohw, r1], [-cadj - ohw, r1]])


BOX_WALL = 0.0762                      # SS310 side / end wall thickness (XML sidewall_thickness), cm
BOX_SIM_Z = (0.019, 149.451)           # simulation box per sector along z_s (end walls incl.), cm
BOX_REAL_Z = (0.0, 171.45)             # slide 6: sheet-metal box 67.5"; flush at eta = 0 read by eye from the drawing
BOX_REAL_R = (90.0, 115.57)            # TDR Fig. 3.12 envelope, incl. the 3.7 cm rail layer (inside the box or not: unknown)
BOX = 'none'         # --box real|sim|none: sector box solid placed with every whole sector (decision 13)


def box_solid(kind, side):
    """8-vertex convex box of one whole sector (side +1: z_s > 0, -1: mirror image) in the sPHENIX frame, vertex
    order as a G4Trap (0-3 at one z end, 4-7 at the other). 'sim': the sPHENIX simulation box. 'real' (user,
    2026-12-18): the simulation box's tilted side walls extended to the TDR depth BOX_REAL_R, length BOX_REAL_Z."""
    P = sim_box_section()
    if kind == 'real':
        r0, r1 = BOX_REAL_R
        L_, R_ = (P[0], P[3]), (P[1], P[2])            # left and right side-wall lines (inner point, outer point)

        def at(line, y):
            (xa, ya), (xb, yb) = line
            return xa + (xb - xa) * (y - ya) / (yb - ya)
        P = np.array([[at(L_, r0), r0], [at(R_, r0), r0], [at(R_, r1), r1], [at(L_, r1), r1]])
        z0, z1 = BOX_REAL_Z
    else:
        z0, z1 = BOX_SIM_Z
    q = [P[0], P[1], P[3], P[2]]                        # G4Trap order: (x lo, y lo), (x hi, y lo), (x lo, y hi), (x hi, y hi)
    return np.array([[x, y, side * z] for z in (z0, z1) for x, y in q])


# ----------------------------------------------------------------------------- geometry helpers

def rot_x(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def rot_y(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])


def unit(v):
    return v / np.linalg.norm(v)


M_A = np.array([[0, 0, 1], [1, 0, 0], [0, 1, 0]], dtype=float)   # (x_s, y_s, z_s) -> (X, Y, Z)
M_B = rot_y(math.pi) @ M_A                  # readout back
LEGACY_READOUT = {'A': 'front', 'B': 'back'}   # old pieces CSVs; B used the same piece frame as back
RZ180 = np.diag([-1.0, -1.0, 1.0])
EDGES = [(0, 1), (1, 3), (3, 2), (2, 0), (4, 5), (5, 7), (7, 6), (6, 4), (0, 4), (1, 5), (2, 6), (3, 7)]
FACES = [(0, 1, 2), (4, 6, 5), (0, 4, 1), (2, 3, 6), (0, 2, 4), (1, 5, 3)]
FACE_V = [[0, 1, 2, 3], [4, 5, 6, 7], [0, 1, 4, 5], [2, 3, 6, 7], [0, 2, 4, 6], [1, 3, 5, 7]]


def hull2d(p):
    p = sorted(map(tuple, p))
    if len(p) < 3:
        return np.array(p)

    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lo, up = [], []
    for q in p:
        while len(lo) >= 2 and cross(lo[-2], lo[-1], q) <= 0:
            lo.pop()
        lo.append(q)
    for q in reversed(p):
        while len(up) >= 2 and cross(up[-2], up[-1], q) <= 0:
            up.pop()
        up.append(q)
    return np.array(lo[:-1] + up[:-1])


def separation(P, Q):
    """Separating-axis lower bound of the distance between convex 8-vertex solids P[i], Q[i] (N,8,3).
    > 0: separated by at least this; <= 0: overlapping (or touching)."""
    def normals(V):
        return np.stack([np.cross(V[:, b] - V[:, a], V[:, c] - V[:, a]) for a, b, c in FACES], 1)
    eP = np.stack([P[:, b] - P[:, a] for a, b in EDGES], 1)
    eQ = np.stack([Q[:, b] - Q[:, a] for a, b in EDGES], 1)
    cr = np.cross(eP[:, :, None, :], eQ[:, None, :, :]).reshape(len(P), -1, 3)
    ax = np.concatenate([normals(P), normals(Q), cr], 1)
    nrm = np.linalg.norm(ax, axis=2)
    ok = nrm > 1e-6
    ax = ax / np.where(ok, nrm, 1)[:, :, None]
    pp = np.einsum('nav,nkv->nak', ax, P)
    qq = np.einsum('nav,nkv->nak', ax, Q)
    gap = np.maximum(qq.min(2) - pp.max(2), pp.min(2) - qq.max(2))
    gap = np.where(ok, gap, -np.inf)
    return gap.max(1)


def load_blocks(path):
    rows = list(csv.DictReader(open(path)))
    for r in rows:
        for k, v in r.items():
            try:
                r[k] = float(v)
            except ValueError:
                pass
    return rows


def lg_frustum(V, A, lg, tap):
    """Convex 8-vertex solid enclosing a block's 4 LGs: the block LG face (0-3) and that face scaled by the
    taper, moved out by the LG height along -axis. Vertex order as a G4Trap (0-3 outer, 4-7 on the block)."""
    face = V[:, :4, :]
    fc = face.mean(1, keepdims=True)
    out = fc + (face - fc) * tap[:, None, None] - A[:, None, :] * lg[:, None, None]
    return np.concatenate([out, face], 1)


def eta_type(e):
    """piece type 1..6 of sPHENIX eta row e (101..124 for z > 0, 99..76 for z < 0)"""
    return (e - 101) // 4 + 1 if e >= 101 else (99 - e) // 4 + 1


def run_etas(m, side, a=1):
    """eta rows of pieces a..m of the z > 0 (side +1) or z < 0 (side -1) sector"""
    return [101 + i for i in range(4 * (a - 1), 4 * m)] if side > 0 else [99 - i for i in range(4 * (a - 1), 4 * m)]


class Piece:
    """Rigid unit in its own frame (origin at the centroid of all its points): one cut piece (k, half), or with
    `etas` any uncut run of a sector pair (pieces 1..m of one sector, or of both)."""

    def __init__(self, rows, k, half, turn, orient, etas=None, label=''):
        if etas is None:
            etas = [101 + 4 * (k - 1) + i for i in range(4)] if half > 0 else [99 - 4 * (k - 1) - i for i in range(4)]
        bl = [r for r in rows if int(r['eta_row']) in etas]
        orient = LEGACY_READOUT.get(orient, orient)  # old pieces CSVs: A / B
        M = M_A if orient == 'front' else M_B
        if turn:
            M = RZ180 @ M
        V = np.array([[[b[f'v{i}{c}'] for c in 'xyz'] for i in range(8)] for b in bl]) @ M.T
        A = np.array([[b['ax'], b['ay'], b['az']] for b in bl]) @ M.T
        F = lg_frustum(V, A, np.array([b['LG'] for b in bl]), np.array([b['LG_taper'] for b in bl]))
        c = np.concatenate([V.reshape(-1, 3), F.reshape(-1, 3)]).mean(0)
        self.V, self.F, self.A = V - c, F - c, A
        sides = [sd for sd in (1, -1) if BOX != 'none' and set(run_etas(6, sd)) <= set(etas)]   # whole sectors
        self.B = (np.array([box_solid(BOX, sd) for sd in sides]) @ M.T - c) if sides else np.zeros((0, 8, 3))
        self.c0 = c                                  # centroid removed (to re-place a sub-run in its parent's spot)
        self.Ad = A * np.sign(A[:, 2:3])            # block axis oriented downstream
        self.k, self.half, self.turn, self.orient = k, half, turn, orient
        self.etas, self.label = list(etas), label
        self.btype = np.array([eta_type(int(b['eta_row'])) for b in bl])   # piece type of each block


def rphys(p):
    """largest physical radius of the corners of a Placed (blocks, LG and sector boxes)"""
    q = p.ext_pts()
    return np.hypot(q[:, 0], q[:, 1]).max()


class Placed:
    def __init__(self, pc, R, t):
        self.pc, self.R, self.t = pc, R, np.asarray(t, float)
        self.V = pc.V @ R.T + self.t
        self.F = pc.F @ R.T + self.t
        self.A = pc.A @ R.T
        self.B = pc.B @ R.T + self.t

    def moved(self, d):
        return Placed(self.pc, self.R, self.t + np.asarray(d, float))

    def solids(self):
        return np.concatenate([self.V, self.F])          # (32,8,3): blocks then LG frusta

    def pts(self):
        return self.solids().reshape(-1, 3)

    def hard(self):
        """solids for the clearance test: the sector boxes if any, else blocks and LG frusta"""
        return self.B if len(self.B) else self.solids()

    def ext_pts(self):
        """all corners incl. the sector boxes (physical extent; pts() = blocks + LG, used for coverage)"""
        return np.concatenate([self.pts(), self.B.reshape(-1, 3)])

    def proj(self, axis):
        """coordinate of all points centrally projected from the target onto z = ZF"""
        p = self.pts()
        return p[:, axis] * L / (p[:, 2] - ZT)


def clearance(new, others):
    """min separation between the solids of `new` and those of the Placed list `others` (+inf if far apart)."""
    if not others:
        return np.inf
    S = new.hard()
    O = np.concatenate([o.hard() for o in others])
    slo, shi = S.min(1) - 2 * GAP, S.max(1) + 2 * GAP
    olo, ohi = O.min(1), O.max(1)
    m = np.all((ohi[None] >= slo[:, None]) & (olo[None] <= shi[:, None]), axis=2)   # (s, o)
    pi, qi = np.nonzero(m)
    if len(pi) == 0:
        return np.inf
    return separation(S[pi], O[qi]).min()


def push(p, direction, others, max_travel=40.0):
    """Move p along -direction (toward its neighbours) as far as possible keeping clearance >= GAP."""
    d = unit(np.asarray(direction, float))
    for _ in range(40):                      # make sure the start is clear
        if clearance(p, others) >= GAP:
            break
        p = p.moved(d * 2.0)
    if clearance(p.moved(-d * max_travel), others) >= GAP:
        return p.moved(-d * max_travel)
    lo, hi = 0.0, max_travel
    for _ in range(14):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if clearance(p.moved(-d * mid), others) >= GAP else (lo, mid)
    return p.moved(-d * lo)


def variants(rows, orient):
    """(xs, ys) quadrant -> (half, turn). front: the variant whose block axes lean with the track (eta tilt
    opening outward, 9 deg azimuthal tilt with the track's Y sign); back: the opposite one, which is what turning the
    whole 'front' layout around gives."""
    out = {}
    for half in (+1, -1):
        for turn in (False, True):
            pc = Piece(rows, 4, half, turn, orient)
            ax = np.arctan2(pc.Ad[:, 0], pc.Ad[:, 2]).mean()
            ay = np.arctan2(pc.Ad[:, 1], pc.Ad[:, 2]).mean()
            sx, sy = (1 if ax > 0 else -1), (1 if ay > 0 else -1)
            if orient == 'back':
                sx, sy = -sx, -sy
            out[(sx, sy)] = (half, turn)
    assert len(out) == 4, out
    return out


# ----------------------------------------------------------------------------- layouts

# ----------------------------------------------------------------------------- STAR FECal modules in the hole corners
# The 48 spare STAR FECal modules (374 in stock, 326 in the LA layout L2; ../ec_LA_STAR_FECal: simulation.md,
# module_spec.md) fill the corners of a square hole (P2, P3; user 2026-12-21). A module: 2 x 2 towers, face 11.114 cm,
# pitch 11.144 cm, 0.6 cm plates at each end of a 37.734 cm stack (18.1 X0), 13.9 cm readout space behind; parallel to
# the beam, its front at the layout's front plane, readout downstream (readout back).
STAR_FACE, STAR_PITCH, STAR_PLATE, STAR_STACK, STAR_READ = 11.114, 11.144, 0.6, 37.734, 13.9
STAR_X0 = STAR_STACK / 18.1          # cm, effective radiation length of the stack
P3_H = None                           # --p3h: P3 hole half-side given (no search)
STAR_FULL = 2 * STAR_PLATE + STAR_STACK + STAR_READ


class Layout(list):
    """the placed sPHENIX pieces, plus STAR modules: list of dicts cx, cy (cm), z0, z1 (module incl. readout space),
    s0, s1 (stack), corner"""
    star = ()
    turned = False          # True: the readout-back layout turned around (its pieces keep orient 'back')


def star_solid(cx, cy, z0, z1):
    h = STAR_FACE / 2
    return np.array([[cx + dx, cy + dy, z] for z in (z0, z1) for dx, dy in ((-h, -h), (h, -h), (-h, h), (h, h))])


def star_stacks(star):
    return np.array([star_solid(m['cx'], m['cy'], m['s0'], m['s1']) for m in star]) if len(star) else np.zeros((0, 8, 3))


def hole_half(placed):
    """projected half-side of a square hole: the nearest block corner to the axis, near the X and Y axes"""
    V = np.concatenate([p.V for p in placed])
    s = L / (V[..., 2] - ZT)
    x, y = V[..., 0] * s, V[..., 1] * s
    return min(np.abs(x[np.abs(y) < 40]).min(), np.abs(y[np.abs(x) < 40]).min())


def star_corners(placed, n=12):
    """n STAR modules in each corner of the square hole (the four corners the same, turned by 90 deg), or None if n do
    not fit. Grid at the module pitch whose outer faces start at the hole edge, moved inward until the module and its
    readout space clear every sector box by GAP; a cell is usable if it lies inside that corner's quarter of the hole,
    reaches R >= RMIN seen from the target and clears the boxes. Pattern (user 2026-12-22, option 1 "tip block"),
    symmetric about the corner diagonal: two modules wide along both hole edges from the corner tip, cells (i, j)
    (i = columns in from the x edge, j = rows in from the y edge) with min(i, j) <= 1, taken in order of max(i, j), mirror
    pairs together; n = 12 gives four deep. (Ranking by area beyond RMIN alone tied 21 cells in P2 and the sort kept the
    loop order: one edge 6 deep, the other 3.)"""
    B = np.concatenate([p.hard() for p in placed])
    zf = B[..., 2].min()
    half = hole_half(placed)

    def clear(c):
        S = star_solid(c[0], c[1], zf, zf + STAR_FULL)
        lo_, hi_ = S.min(0) - 2 * GAP, S.max(0) + 2 * GAP
        m = np.all((B.max(1) >= lo_) & (B.min(1) <= hi_), axis=1)
        return separation(np.repeat(S[None], m.sum(), 0), B[m]).min() if m.any() else np.inf

    def area_out(c):
        g = np.linspace(-STAR_FACE / 2, STAR_FACE / 2, 12)
        X, Y = np.meshgrid(c[0] + g, c[1] + g)
        return (np.hypot(X, Y) >= RMIN).mean()
    c0 = half - STAR_FACE / 2
    lo, hi = 0.0, 15.0
    if clear((c0, c0)) < GAP:
        for _ in range(20):
            mid = 0.5 * (lo + hi)
            lo, hi = (lo, mid) if clear((c0 - mid, c0 - mid)) >= GAP else (mid, hi)
        c0 -= hi
    def usable(i, j):
        c = (c0 - i * STAR_PITCH, c0 - j * STAR_PITCH)
        return min(c) - STAR_FACE / 2 >= 0 and area_out(c) > 0 and clear(c) >= GAP
    pick = []
    for k in range(int(half // STAR_PITCH) + 1):              # k = max(i, j): rings out from the tip
        for m in range(min(k + 1, 2)):                       # m = min(i, j) <= 1: two modules wide
            grp = [(m, k), (k, m)] if m != k else [(k, k)]
            if len(pick) + len(grp) > n:
                continue
            if not all(usable(*g) for g in grp):
                return None
            pick += grp
        if len(pick) == n:
            break
    if len(pick) < n:
        return None
    assert sorted(pick) == sorted((j, i) for i, j in pick), pick      # symmetric about the corner diagonal
    best = [(c0 - i * STAR_PITCH, c0 - j * STAR_PITCH) for i, j in pick]
    out = []
    for k in range(4):
        a = k * math.pi / 2
        for c in best:
            cx, cy = c[0] * math.cos(a) - c[1] * math.sin(a), c[0] * math.sin(a) + c[1] * math.cos(a)
            out.append(dict(cx=cx, cy=cy, z0=zf, z1=zf + STAR_FULL, s0=zf + STAR_PLATE, s1=zf + STAR_PLATE + STAR_STACK,
                            corner=k))
    cl = min(clear((m['cx'], m['cy'])) for m in out)
    assert cl >= GAP - 1e-6, cl
    return out


def with_star(placed, used, n=12):
    star = star_corners(placed, n)
    if star is None:
        raise SystemExit(f'{n} STAR modules per corner do not fit')
    placed.star = star
    used = dict(used)
    tip = max(star, key=lambda m: (m['corner'] == 0) * (m['cx'] + m['cy']))
    used['_notes'] = list(used.get('_notes', [])) + [
        f"- STAR FECal modules in the hole corners: {len(star)} ({n} per corner; of the 48 spare), square hole half-side "
        f"{hole_half(placed):.1f} cm (projected); outermost module centre ({tip['cx']:.1f}, {tip['cy']:.1f}) cm; clearance "
        f">= {GAP} cm to the sector boxes (module + readout space, z {star[0]['z0']:.2f}-{star[0]['z1']:.2f} cm)"]
    return placed, used


def turn_layout(placed, used):
    """readout front as GEMC runs it (user 2026-12-21): the readout-back layout turned 180 deg about the vertical axis
    through the middle of its box z range (as the GEMC mother). The STAR modules are a separate detector: they follow
    the boxes in X (mirrored, X -> -X, as the turn does) but keep their z (front at the EC front, readout downstream):
    turned in z with the boxes, their 52.8 cm would reach 27 cm upstream of the EC front. Their clearance to the
    turned boxes is checked."""
    B = np.concatenate([p.hard() for p in placed])
    zc = 0.5 * (B[..., 2].min() + B[..., 2].max())
    Ry = np.diag([-1.0, 1.0, -1.0])
    c = np.array([0.0, 0.0, zc])
    out = Layout(Placed(p.pc, Ry @ p.R, Ry @ (p.t - c) + c) for p in placed)
    out.turned = True
    out.star = [dict(m, cx=-m['cx']) for m in getattr(placed, 'star', ())]
    if out.star:
        Bt = np.concatenate([p.hard() for p in out])
        cl = min(separation(np.repeat(star_solid(m['cx'], m['cy'], m['z0'], m['z1'])[None], len(Bt), 0), Bt).min()
                 for m in out.star)
        assert cl >= GAP - 1e-6, f'STAR modules vs turned boxes: {cl:.3f} cm'
    used = dict(used)
    used['_notes'] = list(used.get('_notes', [])) + [
        f"- readout front = the readout-back layout above turned 180 deg about the vertical axis through z = {zc:.2f} cm "
        "(the middle of its box z range), as GEMC turns its mother; no re-packing"
        + ("; STAR modules mirrored in X with the boxes, their z kept (readout downstream), clearance to the turned "
           "boxes checked" if out.star else "")]
    return out, used


def build(rows, layout, orient):
    if layout.startswith('S1'):                  # S1, or S1 + flags (v: corner columns, n: no cuts)
        flags = layout[2:]
        if layout == 'S1' and SETUP == 'PVDIS':
            flags = 'nv'                         # PVDIS S1: whole runs only + whole sector corner columns
        return build_slide(rows, orient, flags)
    if layout.startswith('S2'):
        return build_slide(rows, orient, layout[2:])
    if layout in ('P1', 'P2', 'P3') and orient == 'front':   # readout front = readout back turned (user 2026-12-21)
        return turn_layout(*build(rows, layout, 'back'))
    if layout == 'P1':                           # P1 (2026-12-21): 64 sectors, outermost bar aligned, hole circle RMIN
        placed, used = build_pinwheel(rows, orient, 5, nabove=11, align_last=True)
        return Layout(placed), used
    if layout == 'P2':                           # P2 (2026-12-21): 64 sectors, square hole 210 cm, STAR in the corners
        placed, used = build_pinwheel(rows, orient, 4, square=True, nabove=12, hole=105.0, slide=True)
        return with_star(Layout(placed), used)
    if layout.startswith('P1'):                  # earlier recipes: P1n<k>[r]: k bars below Y = 0 per arm; r = reuse
        m = re.fullmatch(r'P1(?:n(\d+))?(r?)', layout)
        return build_pinwheel(rows, orient, int(m.group(1) or 5), m.group(2) == 'r')
    if layout.startswith('P2'):                  # earlier recipe: P2n<k>, pinwheel with a square hole
        m = re.fullmatch(r'P2(?:n(\d+))?', layout)
        return build_pinwheel(rows, orient, int(m.group(1) or 5), square=True)
    if layout == 'P3':                           # P3: pinwheel of quarter-barrel arcs (two per arm), STAR in the corners
        return build_quarter_pinwheel(rows, orient, P3_H)
    raise SystemExit(f'unknown layout {layout}')


def build_slide(rows, orient, flags='', seed=None):
    """S1: the layout of slide p9 (layout/HELIA_ECal_options_latest.pdf), cut as little as possible.
    Flat horizontal bars stacked outward from Y = 0. Units are rigid, uncut runs at native block spacing.
      - bar crossing the beam hole: on each side one sector, pieces m..1 with piece 1 at the hole edge
        (hole circle at the bar's inner |Y| edge, as drawn on the slide);
      - bar outside the hole: one native sector pair m..1|1..m centred at X = 0.
    m = the longest run (<= 6) whose projected outer end stays within the outer circle (+ TOL) at the bar's outer
    |Y| edge: m = 6 means no cut; the outermost bars get cut (slide: blue 5..1|1..5, red 3 2 1 1 2 3).
    Outer corners not reached by a 6-piece run are left uncovered (no extensions), as on the slide.

    S2 = S1 + improvements with the same principle (uncut runs, few cuts, flat bars, SiPM facing the target),
    switched on by flag letters:
      c  one bar centred on Y = 0 (instead of two bars meeting at Y = 0): the stack edges then fall near the hole edge;
      h  only bars lying entirely inside the hole band (|Y| < RMIN) are split into two sector runs; a bar that
         reaches past the hole top becomes a sector-pair bar (it may overlap the hole a little);
      e  split bars start on the hole circle at their OUTER |Y| edge (no uncovered slivers at the hole);
      x  a bar whose run ends more than 10 cm short of the outer circle gets an extension run 1..k (from an unused
         sector, one cut if k < 6) on that side, piece 1 next to the run end (its tilt restarts at 0 deg);
      f  each bar is fanned (turned about X, slide side-view option 2) so its mean axis is FAN deg further out than
         the track in Y, the same way for every bar;
      r  extensions first reuse cut-off leftover runs a..b (no new cut when used whole, one cut when shortened),
         and cut a fresh sector only when that is clearly better. A pre-pass seeds the pool with the leftovers
         that the bar cuts (outermost bars) will produce anyway.
    Readout up: the layout is shifted so the LG tips are at ZF + READOUT (readout space starts at ZF).
    """
    if 'r' in flags and seed is None:
        pre = build_slide(rows, orient, flags.replace('r', ''), seed=[])
        return build_slide(rows, orient, flags, seed=pre[1].pop('_rowcut_leftovers'))
    var = variants(rows, orient)
    cache = {}

    def unit(m, half, turn, full, a=1):
        key = (m, half, turn, full, a)
        if key not in cache:
            etas = run_etas(m, 1) + run_etas(m, -1) if full else run_etas(m, half, a)
            lab = (''.join(str(k) for k in range(m, 0, -1)) + '|' + ''.join(str(k) for k in range(1, m + 1))) if full \
                else ''.join(str(k) for k in range(a, m + 1))
            cache[key] = Piece(rows, 1, half if not full else 0, turn, orient, etas=etas, label=lab)
        return cache[key]

    def at_front(p):
        return p.moved((0, 0, ZF - p.pts()[:, 2].min()))

    def chord(y):
        return math.sqrt(max(RMAX ** 2 - y ** 2, 0.0))

    def outer_x(p, xs):
        return p.proj(0).max() if xs > 0 else -p.proj(0).min()

    def inner_x(p, xs):
        return p.proj(0).min() if xs > 0 else -p.proj(0).max()

    st = dict(nhalf={1: 0, -1: 0}, cuts=0, unused=0, nrun=0, next=0, fan=[], reused=0, rowcut=[])
    pool = {1: [], -1: []}                      # leftover runs [a, b] per sector side
    if seed:
        for half, a, b in seed:
            pool[half].append([a, b])
            st['unused'] += 16 * (b - a + 1)

    def take(half, m, row_cut=True):
        st['nhalf'][half] += 1
        st['nrun'] += 1
        if m < 6:
            st['cuts'] += 1
            if row_cut:
                st['rowcut'].append((half, m + 1, 6))
            if not (row_cut and seed):             # seeded pool already holds the bar-cut leftovers
                st['unused'] += 16 * (6 - m)
                if 'r' in flags:
                    pool[half].append([m + 1, 6])

    def extend(row, last, xs, ys, yc, target):
        """append run 1..k after `last` on side xs so the bar reaches ~target (projected |X|)"""
        xe = outer_x(last, xs)
        if target - xe < 10:
            return
        half, turn = var[(xs, ys)]

        def place_run(a, b):
            q = at_front(Placed(unit(b, half, turn, False, a), np.eye(3), (0, yc, 0)))
            q = q.moved((xs * (xe + 2.0 - inner_x(q, xs)) * (q.pts()[:, 2].mean() - ZT) / L, 0, 0))
            return push(q, (xs, 0, 0), [last])
        cand = []                               # (score, kind, a, b, q)
        for k in range(1, 7):                   # fresh sector, pieces 1..k
            q = place_run(1, k)
            cuts = 1 if k < 6 else 0
            cand.append((abs(outer_x(q, xs) - target) + 20 * cuts + 5, 'fresh', 1, k, q))
        if 'r' in flags:
            for a, b in sorted({tuple(r) for r in pool[half]}):
                for c in range(a, b + 1):       # use a..c of leftover a..b (a cut if c < b)
                    q = place_run(a, c)
                    cuts = 1 if c < b else 0
                    cand.append((abs(outer_x(q, xs) - target) + 20 * cuts, 'pool', a, c, q, b))
        cand = [c_ for c_ in cand if rphys(c_[4]) <= RPHYS]
        if not cand:
            return
        best_c = min(cand, key=lambda c_: c_[0])
        q = best_c[4]
        row.append(q)
        st['next'] += 1
        if best_c[1] == 'fresh':
            take(half, best_c[3], row_cut=False)
        else:
            a, c, b = best_c[2], best_c[3], best_c[5]
            pool[half].remove([a, b])
            st['reused'] += 1
            st['nrun'] += 1
            st['unused'] -= 16 * (c - a + 1)
            if c < b:
                st['cuts'] += 1
                pool[half].append([c + 1, b])

    def make_row(y0, y1, yc, ys):
        """y0, y1: projected |Y| range used for the hole / envelope decisions"""
        ylim = chord(min(y1, RMAX)) + TOL if y1 < RMAX else chord(0.5 * (y0 + RMAX)) + TOL
        target = chord(0.5 * (y0 + y1))
        row = []
        split = (y1 < RMIN) if 'h' in flags else (y0 < RMIN)
        if split:                                   # two sector runs from the hole edge
            ye = y1 if ('e' in flags and y1 < RMIN) else y0
            xin = math.sqrt(max(RMIN ** 2 - ye ** 2, 0.0))
            for xs in (1, -1):
                half, turn = var[(xs, ys)]
                best = None
                for m in range(6, 0, -1):
                    p = at_front(Placed(unit(m, half, turn, False), np.eye(3), (0, yc, 0)))
                    for _ in range(3):
                        p = p.moved((xs * (xin - inner_x(p, xs)) * (p.pts()[:, 2].mean() - ZT) / L, 0, 0))
                    best = p
                    if 'n' in flags or (outer_x(p, xs) <= ylim and rphys(p) <= RPHYS):
                        break
                row.append(best)
                m = len(best.pc.etas) // 4
                take(half, m)
                if 'x' in flags and m == 6:
                    extend(row, best, xs, ys, yc, target)
        else:                                       # sector pair m..1|1..m centred
            turn = var[(1, ys)][1]
            assert var[(-1, ys)][1] == turn
            best = None
            for m in range(6, 0, -1):
                p = at_front(Placed(unit(m, 0, turn, True), np.eye(3), (0, yc, 0)))
                best = p
                if 'n' in flags or (max(outer_x(p, 1), outer_x(p, -1)) <= ylim and rphys(p) <= RPHYS):
                    break
            row.append(best)
            m = len(best.pc.etas) // 8
            take(1, m)
            take(-1, m)
            st['nrun'] -= 1
            if 'x' in flags and m == 6:
                for xs in (1, -1):
                    extend(row, best, xs, ys, yc, target)
        if 'f' in flags:
            allc = np.concatenate([q.pts() for q in row])
            c0 = allc.mean(0)
            ad = np.concatenate([q.A * np.sign(q.A[:, 2:3]) for q in row])
            a_m = math.degrees(math.atan2(ad[:, 1].mean(), ad[:, 2].mean()))
            th = math.degrees(math.atan2(c0[1], c0[2] - ZT))
            sgn = ys if abs(c0[1]) > 1 else 1
            tgt = th + sgn * FAN
            Rx = rot_x(-math.radians(tgt - a_m))
            row = [at_front(Placed(q.pc, Rx @ q.R, Rx @ (q.t - c0) + c0)) for q in row]
            st['fan'].append(tgt - a_m)
        return row

    def push_row(row, prev_row, ys):
        shift = max((ys * q.ext_pts()[:, 1]).max() for q in prev_row) + 1.0 - min((ys * q.ext_pts()[:, 1]).min() for q in row)
        row = [q.moved((0, ys * shift, 0)) for q in row]

        def clear(s_):
            return min(clearance(q.moved((0, -ys * s_, 0)), prev_row) for q in row) >= GAP
        lo, hi = 0.0, 30.0
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if clear(mid) else (lo, mid)
        return [q.moved((0, -ys * lo, 0)) for q in row]

    placed = []
    wy = 21.0
    central = None
    if 'c' in flags:
        central = make_row(0.0, wy / 2, 0.0, 1)
        ym = 0.5 * (min(q.ext_pts()[:, 1].min() for q in central) + max(q.ext_pts()[:, 1].max() for q in central))
        central = [q.moved((0, -ym, 0)) for q in central]
        placed += central
    for ys in (1, -1):
        prev_row = central or []
        yedge = max((ys * q.proj(1)).max() for q in central) if central else 0.0
        while True:
            y0, y1 = yedge, yedge + wy
            if y0 + wy / 2 >= RMAX:                         # bar centre beyond the outer circle: stop
                break
            row = make_row(y0, y1, ys * (y0 + wy / 2), ys)
            if prev_row:
                row = push_row(row, prev_row, ys)
            else:
                shift = GAP / 2 - min((ys * q.ext_pts()[:, 1]).min() for q in row)
                row = [q.moved((0, ys * shift, 0)) for q in row]
            placed += row
            prev_row = row
            yedge = max((ys * q.proj(1)).max() for q in row)
    vnotes = corner_columns(placed, st, var, unit, at_front, chord, nocut='n' in flags) if 'v' in flags else []
    zmin = min(p.pts()[:, 2].min() for p in placed)
    zfront = ZF + (READOUT if orient == 'front' else 0.0)
    placed = [p.moved((0, 0, zfront - zmin)) for p in placed]
    nh = st['nhalf']
    used = {('sectors', 'z>0 side'): nh[1], ('sectors', 'z<0 side'): nh[-1]}
    rowlabels = [f"{p.pc.label}@Y={p.t[1]:.0f}" for p in placed if p.t[1] > -1 and (p.t[0] >= 0 or '|' in p.pc.label)]
    used['_notes'] = [
        f"- slide-style rigid runs: {st['nrun']}; sectors used {nh[1] + nh[-1]} of 64 (per side {nh[1]} / {nh[-1]} of 32); "
        f"cuts {st['cuts']}; blocks cut off and left over {st['unused']}",
        f"- runs, upper half (label@Y, X > 0 side for split bars): {', '.join(rowlabels)}",
        f"- S2 options '{flags}': extension runs {st['next']} ({st['reused']} from leftovers); bar fan turns (deg): "
        f"{', '.join(f'{d:+.1f}' for d in st['fan']) if st['fan'] else 'none'}",
        f"- leftover runs still unused: {sorted(tuple(r) for r in pool[1])} (z>0 side), {sorted(tuple(r) for r in pool[-1])} (z<0 side)"
        + (f"; bar-cut leftovers seeded {len(seed)}, produced in this pass {len(st['rowcut'])}" if seed else ''),
        f"- front of the layout (LG tips / block faces) at z = {zfront:.2f} cm"
        + (f" (readout space {READOUT:.2f} cm in front starts at the old EC front {ZF})" if orient == 'front' else ''),
    ] + vnotes
    used['_rowcut_leftovers'] = st['rowcut']
    return placed, used


def rot_z90(k):
    c, s = round(math.cos(k * math.pi / 2)), round(math.sin(k * math.pi / 2))
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], float)


def corner_columns(placed, st, var, unit, at_front, chord, nocut=False):
    """S1 flag v: fill the four corners left by the sector-pair bars (|Y| > hole rows, |X| > sector-pair end) with
    columns: runs a..b turned by 90 deg about the beam (bars along Y), piece a toward the hole rows, stacked
    outward in X from the sector-pair ends. Each column takes the run whose far end best matches the outer circle:
    a whole cut-off leftover (no cut; S1's own bar-cut leftovers first), part of one (1 cut), or a fresh spare
    sector cut to 1..k (1 cut; its k+1..6 goes to the pool). Score as S2 extensions:
    |reach - target| + 20 per cut (+5 for a fresh sector). Modifies `placed` and `st` in place.
    nocut (flag n): only whole spare sectors 1..6 (no cut, no leftovers); columns may pass the outer circle."""
    pool = [list(r) for r in st['rowcut']]          # [half, a, b] leftover runs
    cols = []
    # nocut: each corner gets an equal share of the spare sectors of its side (its innermost columns)
    corners = [(sx, sy) for sx in (1, -1) for sy in (1, -1)]
    pref = {c: var[(1, -c[0] if c[1] > 0 else c[0])][0] for c in corners}
    cap = {c: (NSTOCK - st['nhalf'][pref[c]]) // sum(pref[d] == pref[c] for d in corners) for c in corners}
    for sx in (1, -1):
        for sy in (1, -1):
            k = 1 if sy > 0 else 3                  # turns +X into +Y (k = 1) or -Y (k = 3)
            Rk = rot_z90(k)
            # before the turn Y maps to -X (k = 1) or +X (k = 3): azimuthal tilt toward sx needs ys as below
            ys_pref = -sx if k == 1 else sx
            half_pref = var[(1, ys_pref)][0]
            full = [q for q in placed if '|' in q.pc.label and sy * q.t[1] > 0]
            xa = max((sx * q.proj(0)).max() for q in full) + 1.0
            ncol = 0
            while not (nocut and ncol >= cap[(sx, sy)]):
                near = [q for q in placed if (sx * q.proj(0)).max() > xa - 40 and (sy * q.proj(1)).max() > 40]
                cand = []

                def put(half, a, b):
                    turn = var[(1, ys_pref)][1] if half == half_pref else var[(1, -ys_pref)][1]
                    pc = unit(b, half, turn, False, a)
                    q = at_front(Placed(pc, Rk, (0, 0, 0)))
                    # projected: inner X edge 2 cm beyond xa, bottom well above the hole rows; down to contact,
                    # then sideways to contact, then down again
                    for _ in range(3):
                        f = (q.pts()[:, 2].mean() - ZT) / L
                        q = q.moved((sx * (xa + 2.0 - (sx * q.proj(0)).min()) * f,
                                     sy * (200.0 - (sy * q.proj(1)).min()) * f, 0))
                    for _ in range(120):                # clear of the sector-pair ends (and their boxes) before going down
                        if clearance(q, near) >= GAP:
                            break
                        q = q.moved((sx * 0.5, 0, 0))
                    q = push(q, (0, sy, 0), near, max_travel=150.0)
                    q = push(q, (sx, 0, 0), near, max_travel=10.0)
                    q = push(q, (0, sy, 0), near, max_travel=20.0)
                    return q
                xc = xa + 10.0
                target = chord(xc)
                for half in ((half_pref,) if nocut else (half_pref, -half_pref)):
                    for kk in ((6,) if nocut else range(1, 7)):
                        if st['nhalf'][half] >= NSTOCK:
                            break
                        q = put(half, 1, kk)
                        cut = 1 if kk < 6 else 0
                        cand.append((abs((sy * q.proj(1)).max() - target) + 20 * cut + 5 + (0 if half == half_pref else 3),
                                     'fresh', half, 1, kk, q, None))
                for ip, (half, a, b) in enumerate([] if nocut else pool):
                    for c in range(a, b + 1):
                        q = put(half, a, c)
                        cut = 1 if c < b else 0
                        cand.append((abs((sy * q.proj(1)).max() - target) + 20 * cut, 'pool', half, a, c, q, ip))
                cand = [c_ for c_ in cand if rphys(c_[5]) <= RPHYS and clearance(c_[5], near) >= GAP - 1e-3]
                if not cand:
                    break
                best = min(cand, key=lambda c_: c_[0])
                _, kind, half, a, c, q, ip = best
                bottom = (sy * q.proj(1)).min()
                if target - bottom < 12.0:          # nothing useful left to cover in this corner
                    break
                placed.append(q)
                if kind == 'fresh':
                    st['nhalf'][half] += 1
                    if c < 6:
                        st['cuts'] += 1
                        pool.append([half, c + 1, 6])
                        st['unused'] += 16 * (6 - c)
                else:
                    a0, b0 = pool[ip][1], pool[ip][2]
                    pool.pop(ip)
                    st['unused'] -= 16 * (c - a0 + 1)
                    if c < b0:
                        st['cuts'] += 1
                        pool.append([half, c + 1, b0])
                st['nrun'] += 1
                cols.append(f"{q.pc.label}{'*' if kind == 'fresh' else ''}@X={q.t[0]:.0f}")
                xa = (sx * q.proj(0)).max() + 1.0
                ncol += 1
    return [f"- corner columns (runs turned 90 deg; * = from a fresh spare sector, else a leftover): "
            f"{len(cols)}: {', '.join(cols)}",
            f"- leftover runs still unused after the corners: {sorted(tuple(r) for r in pool)}"]


def build_pinwheel(rows, orient, nneg=5, reuse=False, square=False, min_inside=30.0, nabove=None, align_last=False,
                   hole=None, slide=False):
    """P1: pinwheel of uncut sectors, no cuts (PVDIS: annulus width 150 cm ~ one uncut 1..6 run).
    One arm (the right one, X > 0) is a stack of horizontal bars, each one uncut sector run 1..6 with piece 1
    inward; the other three arms are this arm turned by 90, 180, 270 deg about the beam.
      - `nneg` bars below Y = 0 start on the hole circle (at the bar's inner |Y| edge): they fill the hole corner
        that the next arm leaves open;
      - bars above Y = 0 start at the seam with the next arm (its outer edge, which is this arm's lowest bar edge
        turned by 90 deg) or on the hole circle, whichever is further out; then moved out until the 3D
        clearance to the next arm is >= GAP;
      - bars are added above Y = 0 while at least `min_inside` cm of the run (projected) lies inside RMAX;
      - square (P2): every bar starts on one line X = s (s = the seam), so the hole is a square of half-side s
        (s >= RMIN); all bars are then moved out together until the 3D clearance to the other arms is >= GAP;
      - iron: a bar reaching past RPHYS (physical radius) is cut to its longest run 1..m inside RPHYS (one cut each);
      - reuse (P1r): the cut-off runs m+1..6 are put, whole (no new cut), after the outer end of bars that stop short
        of the outer limit, where they fit (RPHYS, clearance GAP to everything).
    Stock: a bar's sector side follows the quadrant rule (variants). If one side needs more than 32 sectors over
    the four arms, the bars nearest Y = 0 above it take the other side (the other azimuthal tilt).
    z anchor (decision 2): the upstream-most point (box front; readout front: also the readout space in front of the LG
    tips) is at ZF.
    2026-12-21 (user): nabove = a fixed number of bars above Y = 0 (instead of the min_inside rule), so that all 64
    sectors are used; align_last = the outermost bar keeps the projected start of the bar below it (it is not pushed
    toward the hole); hole = the square hole's minimum half-side (instead of RMIN).
    2026-12-22 (user): slide (square only) = the whole arm slides along -Y (toward the next arm, whose hole face its
    lowest bar faces) until the 3D clearance to the other arms is GAP. The bars are stacked from Y = 0, so the lowest
    bar ended ~8 cm (boxes) short of the next arm, a ~19 cm strip below 10 X0 seen from the target at each arm junction
    (4.3 % of R 100-250 empty in P2); the slide moves that strip to the arm's outer end. All arms are turned copies,
    so all four junctions close at once; the square hole is unchanged."""
    var = variants(rows, orient)
    hmin = RMIN if hole is None else hole
    runs = {}

    def run(half, turn):
        if (half, turn) not in runs:
            runs[(half, turn)] = Piece(rows, 1, half, turn, orient, etas=run_etas(6, half), label='123456')
        return runs[(half, turn)]

    def front_z(p):
        # upstream-most physical point (decision 2): the box front if any; readout front: also the readout space in front of the LG tips
        z = p.pts()[:, 2].min() - (READOUT if orient == 'front' else 0.0)
        return min(z, p.B[..., 2].min()) if len(p.B) else z

    def at_front(p):
        return p.moved((0, 0, ZF - front_z(p)))

    def inner_x(p):
        return p.proj(0).min()

    def start_at(p, x):
        for _ in range(3):
            p = p.moved(((x - inner_x(p)) * (p.pts()[:, 2].mean() - ZT) / L, 0, 0))
        return p

    def xin(y):
        return math.sqrt(max(RMIN ** 2 - y ** 2, 0.0))

    def rz(k):
        c, s = round(math.cos(k * math.pi / 2)), round(math.sin(k * math.pi / 2))
        return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]], float)

    def turned(p, k):
        R = rz(k)
        return Placed(p.pc, R @ p.R, R @ p.t)

    def stack_rows(ys, n_or_rule, x_start, side_of):
        """bars on side ys of Y = 0, outward; x_start(y0) gives the projected start for the nominal band y0..y1"""
        out = []
        prev = []
        yedge = 0.0
        i = 0
        wy = 21.0
        while True:
            y0 = yedge
            xs0 = x_start(y0)
            if isinstance(n_or_rule, int):
                if i >= n_or_rule:
                    break
            elif math.sqrt(max(RMAX ** 2 - (y0 + wy / 2) ** 2, 0.0)) - xs0 < min_inside:
                break
            half, turn = var[(1, side_of(i))]
            p = start_at(at_front(Placed(run(half, turn), np.eye(3), (0, ys * (y0 + wy / 2), 0))), xs0)
            row = [p]
            if prev:
                row = push_row_(row, prev, ys)
            else:
                shift = GAP / 2 - (ys * p.ext_pts()[:, 1]).min()
                row = [p.moved((0, ys * shift, 0))]
            out += row
            prev = row
            yedge = max((ys * q.proj(1)).max() for q in row)
            i += 1
        return out

    def push_row_(row, prev_row, ys):
        shift = max((ys * q.ext_pts()[:, 1]).max() for q in prev_row) + 1.0 - min((ys * q.ext_pts()[:, 1]).min() for q in row)
        row = [q.moved((0, ys * shift, 0)) for q in row]

        def clear(s_):
            return min(clearance(q.moved((0, -ys * s_, 0)), prev_row) for q in row) >= GAP
        lo, hi = 0.0, 30.0
        for _ in range(14):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if clear(mid) else (lo, mid)
        return [q.moved((0, -ys * lo, 0)) for q in row]

    # bars below Y = 0: on the hole circle
    neg = stack_rows(-1, nneg, (lambda y0: hmin) if square else (lambda y0: xin(y0)), lambda i: -1)
    seam = max(-q.proj(1).min() for q in neg)          # the next arm's outer edge, projected
    if square:
        seam = max(seam, hmin)
        neg = [start_at(q, seam) for q in neg]
    nxt = [turned(q, 1) for q in neg]                   # the next arm's bars near the seam
    # count the bars above Y = 0 first (side rule decided after the count)
    probe = stack_rows(+1, nabove, lambda y0: max(seam, xin(y0)), lambda i: +1)
    npos = len(probe)
    nflip = max(0, npos - NSTOCK // 4)
    if nneg + nflip > NSTOCK // 4:
        raise SystemExit(f'P1: {npos} + {nneg} bars per arm do not fit the stock of {NSTOCK} per side')
    pos = stack_rows(+1, nabove, lambda y0: max(seam, xin(y0)), lambda i: -1 if i < nflip else +1) if nflip else probe
    # 3D clearance at the seam: move each bar above Y = 0 outward until clear of the next arm, or inward (toward
    # the next arm, not past the hole circle) until the clearance is GAP
    moved = []
    if square:
        # all bars of the arm move out together (the other arms are its turned copies) until clear
        d = 0.0
        arm0 = neg + pos
        while d < 20:
            arm_d = [start_at(q, seam + d) for q in arm0]
            others = [turned(q, k) for k in (1, 2, 3) for q in arm_d]
            if min(clearance(q, others) for q in arm_d) >= GAP:
                break
            d += 0.25
        neg, pos = arm_d[:len(neg)], arm_d[len(neg):]
        moved = [d]
    slid = 0.0
    if square and slide:
        def slide_ok(s_):
            a = [q.moved((0, -s_, 0)) for q in neg + pos]
            others = [turned(q, k) for k in (1, 2, 3) for q in a]
            return min(clearance(q, others) for q in a) >= GAP
        assert slide_ok(0.0)
        while slid < 30 and slide_ok(slid + 0.5):
            slid += 0.5
        lo, hi = slid, slid + 0.5
        for _ in range(12):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if slide_ok(mid) else (lo, mid)
        slid = lo
        neg = [q.moved((0, -slid, 0)) for q in neg]
        pos = [q.moved((0, -slid, 0)) for q in pos]
    for j, q in enumerate([] if square else pos):
        x0 = inner_x(q)
        while clearance(q, nxt) < GAP and inner_x(q) - x0 < 20:
            q = q.moved((0.25, 0, 0))
        room = inner_x(q) - xin(q.proj(1).min())
        if room > 0:
            q = push(q, (1, 0, 0), nxt, max_travel=room * (q.pts()[:, 2].mean() - ZT) / L)
        pos[j] = q
        moved.append(inner_x(q) - x0)
    if align_last and len(pos) > 1:
        q = pos[-1]
        for _ in range(3):
            q = q.moved(((inner_x(pos[-2]) - inner_x(q)) * (q.pts()[:, 2].mean() - ZT) / L, 0, 0))
        moved[-1] += inner_x(q) - inner_x(pos[-1])
        pos[-1] = q
    arm = neg + pos
    # iron: trim each bar to the longest run 1..m inside RPHYS; keep the cut-off run m+1..6
    pool, trims, dropped = [], [], 0
    for j, q in enumerate(arm):
        if rphys(q) <= RPHYS:
            continue
        half, turn = q.pc.half, q.pc.turn
        best = None
        for m in range(5, 0, -1):
            pm = Piece(rows, 1, half, turn, orient, etas=run_etas(m, half), label=''.join(map(str, range(1, m + 1))))
            qm = Placed(pm, q.R, q.t + q.R @ (pm.c0 - q.pc.c0))
            if rphys(qm) <= RPHYS:
                best = qm
                break
        arm[j] = best
        if best is None:
            dropped += 1
        else:
            pool.append([half, m + 1])
            trims.append(f"{q.t[1]:.0f}:1..{m}")
    arm = [q for q in arm if q is not None]
    ncut = len(trims)
    reused = []
    if reuse:
        def outer_x(p):
            return p.proj(0).max()
        # bars ordered by how far their end falls short of the outer limit
        order = sorted(arm, key=lambda b: outer_x(b) - math.sqrt(max(RMAX ** 2 - np.abs(b.proj(1)).max() ** 2, 0.0)))
        for b in order:
            if not pool:
                break
            ymax = np.abs(b.proj(1)).max()
            room = math.sqrt(max(RMAX ** 2 - ymax ** 2, 0.0)) - outer_x(b)
            if room < 8:
                continue
            others = [o for o in arm if o is not b]
            best = None
            for ip, (half, a) in enumerate(pool):
                turn = [t for (xs_, ys_), (h_, t) in var.items() if xs_ == 1 and h_ == half][0]
                pe = Piece(rows, 1, half, turn, orient, etas=run_etas(6, half, a),
                           label=''.join(map(str, range(a, 7))))
                q = at_front(Placed(pe, np.eye(3), (0, b.t[1], 0)))
                q = q.moved((0, b.pts()[:, 1].mean() - q.pts()[:, 1].mean(), 0))
                q = q.moved(((outer_x(b) + 2.0 - inner_x(q)) * (q.pts()[:, 2].mean() - ZT) / L, 0, 0))
                q = push(q, (1, 0, 0), [b])
                if rphys(q) > RPHYS:
                    continue
                allo = others + [turned(o, k) for k in (1, 2, 3) for o in arm]
                if clearance(q, allo) < GAP:
                    continue
                gain = outer_x(q) - outer_x(b)
                if best is None or gain > best[0]:
                    best = (gain, ip, q)
            if best is not None and best[0] > 8:
                arm.append(best[2])
                reused.append(f"{best[2].pc.label}@{b.t[1]:.0f}")
                pool.pop(best[1])
    placed = [turned(q, k) for k in range(4) for q in arm]
    dz = ZF - min(front_z(p) for p in placed)
    placed = [p.moved((0, 0, dz)) for p in placed]
    zfront = min(p.pts()[:, 2].min() for p in placed)
    nh = {1: 0, -1: 0}
    for q in arm:
        if q.pc.etas[0] in (101, 99):              # runs starting at piece 1 = one sector each
            nh[q.pc.half] += 4
    # every bar of one arm against all other bars (the other arms are its turned copies)
    seam_cl = min(clearance(q, [o for o in placed if o is not placed[j]]) for j, q in enumerate(placed[:len(arm)]))
    if seam_cl < GAP - 1e-3:
        raise SystemExit(f'P1 with nneg = {nneg}: bars closer than GAP ({seam_cl:.3f} cm)')
    used = {('sectors', 'z>0 side'): nh[1], ('sectors', 'z<0 side'): nh[-1]}
    used['_notes'] = [
        f"- pinwheel of uncut 1..6 runs: {len(arm)} bars per arm ({nneg} below Y = 0 {'on the square hole edge' if square else 'on the hole circle'}, {npos} above), "
        f"4 arms; sectors used {nh[1] + nh[-1]} of 64 (per side {nh[1]} / {nh[-1]} of 32); cuts {4 * ncut}",
        f"- iron (physical R <= {RPHYS:g} cm): bars cut per arm (Y:kept run) {', '.join(trims) or 'none'}; "
        f"bars dropped per arm {dropped}; cut-off runs reused per arm (run@bar Y) {', '.join(reused) or 'none'}; "
        f"cut-off runs left over per arm {['%d..6' % a for _, a in pool]}",
        f"- bars above Y = 0 given the other sector side for the stock (other azimuthal tilt): {nflip} per arm",
        (f"- square hole: all bars start at projected |X| or |Y| = {seam + moved[0]:.1f} cm "
         f"(hole corners at R {math.sqrt(2) * (seam + moved[0]):.0f} cm)" if square else '')
        + ('; ' if square else '- ') + f"seam (projected) at X = {seam:.1f} cm; bars moved out for 3D clearance (cm): "
        f"{', '.join(f'{d:+.2f}' for d in moved)}; min clearance of any bar to any other {seam_cl:.3f} cm (GAP {GAP})"
        + (f"; arm slid {slid:.2f} cm along -Y toward the next arm (junction closed to GAP)" if slid else ''),
        "- bar starts (projected X) and centres (Y), right arm: "
        + ', '.join(f"{inner_x(q):.0f}@{q.t[1]:.0f}" for q in sorted(arm, key=lambda q: q.t[1])),
        f"- front of the layout (LG tips / block faces) at z = {zfront:.2f} cm; upstream-most point (box front"
        + (f", or readout space {READOUT:.2f} cm in front of the LG tips" if orient == 'front' else '') + f") at the old EC front {ZF}",
    ]
    return placed, used


def build_quarter_pinwheel(rows, orient, h=None):
    """P3 (user, 2026-12-20): pinwheel like P2, but every arm is two quarter-arcs of the sPHENIX barrel side by side.
    An arc is 8 consecutive whole sectors of one sPHENIX half (z_s > 0 or z_s < 0) exactly as sPHENIX places them,
    11.25 deg apart about the barrel axis (no change to the sPHENIX arrangement, user: "minimum change"). In the right
    arm (X > 0) the barrel axis runs along X, each bar is one sector with piece 1 at the hole, and the arc curves in
    YZ: readout front, concave toward the target (readout at the barrel's inner radius, as in sPHENIX); readout back
    (default, as P1/P2), the same arc turned around: convex toward the target, readout downstream. The z_s < 0 arc is turned 180 deg about the beam so its piece 1 is inward too; per
    arm one arc of each half (stock 32 / 32, all 64 sectors used).
    Free rigid placement only (user, 2026-12-20: "start by putting two arc in perfect parrelel side by side, then
    move one of them a few cm downstream, then move it closer to the other to cover the gap ... don't tilt them or
    have them overlap"):
      - both arcs untilted and parallel: mean direction along the beam, no turn about the barrel axis;
      - which half takes the lower arc: both tried, smaller median track-to-fiber angle;
      - the upper arc sits dz downstream of the lower one and is slid in Y until, seen from the target, its block
        edge meets the lower arc's (no gap, no overlap along the seam, R < RMAX - 10); dz is the smallest that
        keeps the box clearance >= GAP;
      - bars start at projected X = h, the lower arc's lowest edge at projected Y = -h: a square hole of half-side
        h, like P2 (user, 2026-12-20); then all arms move out together until the box clearance between arms is GAP.
        h: given, or (user 2026-12-21) the smallest h in 95-105 cm (the earlier 105 cm shrunk by up to 10 cm) for which
        the arms keep their shape (upper-arc offset as at 105 cm) and 12 STAR modules fit in each corner (star_corners).
    z anchor (decision 2): upstream-most point at ZF, as P1/P2."""
    dphi = 2 * math.pi / 32
    # piece 1 inward (bars toward +X): readout front turns the z_s < 0 sector, readout back (frame turned about Y) the z_s > 0 one
    pcs = {sd: Piece(rows, 1, sd, (sd < 0) if orient == 'front' else (sd > 0), orient, etas=run_etas(6, sd), label='123456')
           for sd in (1, -1)}

    def front_z(p):
        z = p.pts()[:, 2].min() - (READOUT if orient == 'front' else 0.0)
        return min(z, p.B[..., 2].min()) if len(p.B) else z

    def gmove(g, R=np.eye(3), t=(0, 0, 0)):
        return [Placed(p.pc, R @ p.R, R @ p.t + np.asarray(t, float)) for p in g]

    def gproj(g, axis):
        return np.concatenate([p.proj(axis) for p in g])

    def at_front(g, zf=ZF):
        return gmove(g, t=(0, 0, zf - min(front_z(p) for p in g)))

    def arc(sd, beta):
        pc = pcs[sd]
        g = [Placed(pc, rot_x(k * dphi), rot_x(k * dphi) @ pc.c0) for k in range(8)]   # native barrel, axis = X
        assert min(p.V[..., 0].min() for p in g) > -5, 'arc bars must run toward +X (piece 1 inward)'
        cen = np.concatenate([p.V.mean(1) for p in g])
        gam = math.atan2(cen[:, 1].mean(), cen[:, 2].mean())        # mean direction in YZ -> +Z (front: concave
        if orient == 'back':                                         # side, readout, toward the target) or -Z (back:
            gam -= math.pi                                           # the front arc turned around, readout downstream)
        g = gmove(g, rot_x(gam))
        assert abs(np.concatenate([p.V.mean(1) for p in g])[:, 1].mean()) < 1e-6
        return gmove(g, rot_x(math.radians(beta)))

    def place(g, x0, ybot, zf=ZF):
        """projected inner X at x0 and lowest projected Y at ybot (each a few fixed-point steps), front at zf"""
        g = at_front(g, zf)
        for _ in range(4):
            zm = np.mean([p.pts()[:, 2].mean() for p in g])
            f = (zm - ZT) / L
            g = gmove(g, t=((x0 - gproj(g, 0).min()) * f, (ybot - gproj(g, 1).min()) * f, 0))
            g = at_front(g, zf)
        return g

    def gclear(g, others):
        return min(clearance(p, others) for p in g)

    def arm(sides, hh):
        lo = place(arc(sides[0], 0.0), hh, -hh)
        ylt = gproj(lo, 1).max()
        xs = np.arange(hh + 15.0, math.sqrt((RMAX - 10.0) ** 2 - ylt ** 2), 2.0)
        ys = np.arange(ylt - 25.0, ylt + 25.0, 0.1)
        XX, YY = np.meshgrid(xs, ys)
        D = np.stack([XX.ravel(), YY.ravel(), np.full(XX.size, L)], 1)
        D /= np.linalg.norm(D, axis=1)[:, None]

        def edge(g, top):
            """per projected X column, the block edge seen from the target: top (max Y) or bottom (min Y)"""
            hit = trace(np.concatenate([p.V for p in g]), np.array([0, 0, ZT]), D).reshape(XX.shape) > 0
            yy = np.where(hit, YY, -np.inf if top else np.inf)
            e = yy.max(0) if top else yy.min(0)
            return np.where(np.isfinite(e), e, np.nan)

        lt = edge(lo, True)

        def fit(dz):
            up = place(arc(sides[1], 0.0), hh, ylt, zf=ZF + dz)
            for _ in range(3):                       # slide in Y until the projected edges meet (min overlap 0)
                s = np.nanmin(lt - edge(up, False))
                f = (np.mean([p.pts()[:, 2].mean() for p in up]) - ZT) / L
                up = gmove(up, t=(0, s * f, 0))
            return up, gclear(up, lo)

        dz = 0.0
        up, c = fit(dz)
        while c < GAP:
            dz += 1.0
            if dz > 60:
                raise SystemExit('P3: no downstream offset up to 60 cm clears the boxes')
            up, c = fit(dz)
        if dz > 0:                                   # smallest dz: bisect in the last 1 cm step
            a, b = dz - 1.0, dz
            for _ in range(6):
                m = 0.5 * (a + b)
                um, cm = fit(m)
                a, b, up = (a, m, um) if cm >= GAP else (m, b, up)
            dz = b
        ov = lt - edge(up, False)
        arm.info = (dz, float(np.nanmin(ov)), float(np.nanmax(ov)))
        return lo, up

    def rz(k):
        c, s_ = round(math.cos(k * math.pi / 2)), round(math.sin(k * math.pi / 2))
        return np.array([[c, -s_, 0], [s_, c, 0], [0, 0, 1]], float)

    def pinwheel(a0):
        """four arms from the right arm a0; all arms moved out (right arm along +X) until clearance >= GAP"""
        def four(e):
            r = gmove(a0, t=(e, 0, 0))
            return [q for k in range(4) for q in gmove(r, rz(k))]
        def cl(e):
            pl = four(e)
            n = len(a0)
            return min(clearance(q, pl[n:]) for q in pl[:n])
        e = 0.0                                      # outward only, as P2: the hole stays at half-side >= h
        while cl(e) < GAP:
            e += 2.0
        a, b = 0.0, e
        if cl(a) >= GAP:
            b = a
        else:
            for _ in range(14):
                m = 0.5 * (a + b)
                a, b = (a, m) if cl(m) >= GAP else (m, b)
        return four(b), b

    def med_inc(g):
        return float(np.median(incidence(g)[:, 2]))

    # 1) which half takes the lower arc, on a nominal arm (h = 80): smaller median incidence
    best = None
    scan = []
    for sides in ((1, -1), (-1, 1)):
        lo = place(arc(sides[0], 0.0), 80.0, -80.0)
        m = med_inc(lo + place(arc(sides[1], 0.0), 80.0, gproj(lo, 1).max()))
        scan.append(f"lower arc z_s {'>' if sides[0] > 0 else '<'} 0: median incidence {m:.1f} deg")
        if best is None or m < best[0]:
            best = (m, sides)
    _, sides = best
    # 2) hole half-side (user 2026-12-21): the earlier square (h = 105 cm) shrunk by up to 10 cm, but only as far as the
    #    arms keep their shape (the upper arc's downstream offset as at h = 105, +0.5 cm: a smaller h makes the upper arc
    #    clear the next arm only by going far downstream) and 12 STAR modules fit in each corner: the smallest such h,
    #    by bisection over whole cm (the offset grows as h shrinks)
    arm(sides, 105.0)
    base = arm.info[0]
    tried, cache = [], {}

    def attempt(hh):
        if hh not in cache:
            lo_, up_ = arm(sides, hh)
            info_ = arm.info
            ok = info_[0] <= base + 0.5
            star_ = None
            if ok:
                placed_, e_ = pinwheel(lo_ + up_)
                dz_ = ZF - min(front_z(p) for p in placed_)
                placed_ = Layout(p.moved((0, 0, dz_)) for p in placed_)
                star_ = star_corners(placed_, 12)
                ok = star_ is not None
            tried.append(f"h {hh:.0f}: upper arc +{info_[0]:.2f} cm, " + ('12 STAR per corner fit' if ok else
                         'STAR do not fit' if info_[0] <= base + 0.5 else 'arms change shape'))
            cache[hh] = (ok, (hh, placed_, e_, lo_, up_, info_, star_) if ok else None)
        return cache[hh]
    if h is not None:
        ok, res = attempt(float(h))
    else:
        lo_h, hi_h = 95, 105
        if not attempt(float(hi_h))[0]:
            raise SystemExit('P3: h = 105 cm does not hold 12 STAR modules per corner')
        if attempt(float(lo_h))[0]:
            hi_h = lo_h
        while hi_h - lo_h > 1:
            mid = (lo_h + hi_h) // 2
            if attempt(float(mid))[0]:
                hi_h = mid
            else:
                lo_h = mid
        ok, res = attempt(float(hi_h))
    if not ok:
        raise SystemExit('P3: no hole half-side fits')
    hh, placed, e, lo, up, info, star = res
    placed.star = star
    n = len(lo) + len(up)
    # GAP applies between arcs; inside an arc the sectors keep the native sPHENIX spacing (placed: 8 per arc in order)
    cl = min(clearance(placed[i], [o for j, o in enumerate(placed) if j // 8 != i // 8]) for i in range(n))
    if cl < GAP - 1e-3:
        raise SystemExit(f'P3: boxes of different arcs closer than GAP ({cl:.3f} cm)')
    inarc = min(clearance(lo[i], [lo[i + 1]]) for i in range(7))
    used = {('sectors', 'z>0 side'): 32, ('sectors', 'z<0 side'): 32}
    used['_notes'] = [
        "- 4 arms x 2 quarter-arcs of the sPHENIX barrel (8 whole sectors each, native 11.25 deg spacing, unchanged); "
        "sectors used 64 of 64 (32 / 32 per side); cuts 0",
        f"- box clearance inside an arc (native sPHENIX spacing, {BOX} box): {inarc:.3f} cm",
        "- both arcs untilted and parallel (no turn about the barrel axis); lower-arc half (nominal h = 80): " + '; '.join(scan),
        f"- chosen: lower arc z_s {'>' if sides[0] > 0 else '<'} 0",
        f"- hole half-side h (upper-arc offset at h = 105: {base:.2f} cm): " + '; '.join(tried)
        + f"; chosen h = {hh:.0f} cm, arms then moved out by {e:+.2f} cm for the box clearance",
        f"- STAR FECal modules in the hole corners: {len(star)} (12 per corner; of the 48 spare), square hole half-side "
        f"{hole_half(placed):.1f} cm (projected); clearance >= {GAP} cm to the sector boxes",
        f"- upper arc {info[0]:.2f} cm downstream of the lower one, slid until the block edges seen from the target "
        f"meet: projected overlap along the seam (R < {RMAX - 10:.0f}) min {info[1]:+.2f}, max {info[2]:+.2f} cm",
        f"- min box clearance between arcs {cl:.3f} cm (GAP {GAP})",
    ]
    return placed, used


# ----------------------------------------------------------------------------- ray tracing

def block_planes(V):
    cen = V.mean(1)
    n = np.empty((V.shape[0], 6, 3))
    for f, (a, b, c) in enumerate(FACES):
        nn = np.cross(V[:, b] - V[:, a], V[:, c] - V[:, a])
        nn /= np.linalg.norm(nn, axis=1)[:, None]
        s = np.sign(np.einsum('ij,ij->i', nn, V[:, a] - cen))
        n[:, f] = nn * s[:, None]
    d = np.stack([np.einsum('ij,ij->i', n[:, f], V[:, FACE_V[f]].mean(1)) for f in range(6)], 1)
    return n, d


def trace(V, o, D, cone_deg=2.5, return_best=False):
    """absorber path length along rays o + t D (D unit, (N,3)) through convex blocks V (B,8,3)."""
    n, d = block_planes(V)
    cdir = V.mean(1) - o
    cdir /= np.linalg.norm(cdir, axis=1)[:, None]
    no_all = np.einsum('k,bfk->bf', o, n)
    path = np.zeros(len(D))
    best = np.full(len(D), -1)
    for i0 in range(0, len(D), 500):
        Dc = D[i0:i0 + 500]
        sel = (Dc @ cdir.T) > math.cos(math.radians(cone_deg))
        bi = np.unique(np.nonzero(sel)[1])
        if len(bi) == 0:
            continue
        nd = np.einsum('rk,bfk->rbf', Dc, n[bi])
        with np.errstate(divide='ignore', invalid='ignore'):
            t = (d[bi] - no_all[bi])[None] / nd
        tin = np.where(nd < 0, t, -np.inf).max(2)
        tout = np.where(nd > 0, t, np.inf).min(2)
        Lb = np.clip(tout - tin, 0, None)
        path[i0:i0 + 500] = Lb.sum(1)
        best[i0:i0 + 500] = np.where(Lb.max(1) > 0, bi[Lb.argmax(1)], -1)
    return (path, best) if return_best else path


NRAYS = 200000


def trace_annulus(placed):
    """Uniformly random rays (fixed seed) over the annulus at z = ZF: no aliasing with straight cracks.
    Returns X, Y, absorber path (cm), piece type of the block with the longest path (0 if none)."""
    rng = np.random.default_rng(12345)
    r = np.sqrt(rng.uniform(RMIN ** 2, RMAX ** 2, NRAYS))
    ph = rng.uniform(0, 2 * math.pi, NRAYS)
    # sort spatially (coarse cells) so each 500-ray chunk of the tracer only meets nearby blocks
    order = np.lexsort((np.floor(r * np.sin(ph) / 5), np.floor(r * np.cos(ph) / 5)))
    r, ph = r[order], ph[order]
    X, Y = r * np.cos(ph), r * np.sin(ph)
    D = np.stack([X, Y, np.full_like(X, L)], 1)
    D /= np.linalg.norm(D, axis=1)[:, None]
    path, best = trace(np.concatenate([p.V for p in placed]), np.array([0, 0, ZT]), D, return_best=True)
    star = getattr(placed, 'star', ())
    if len(star):        # STAR stacks, as the sPHENIX-block path of the same X0 (so path / X0 stays the depth in X0)
        path = path + trace(star_stacks(star), np.array([0, 0, ZT]), D, cone_deg=8.0) * X0 / STAR_X0
    btype = np.concatenate([p.pc.btype for p in placed])
    return X, Y, path, np.where(best >= 0, btype[np.clip(best, 0, None)], 0)


def incidence(placed):
    out = []
    for p in placed:
        c = p.V.mean(1)
        tr = c - np.array([0, 0, ZT])
        tr /= np.linalg.norm(tr, axis=1)[:, None]
        ang = np.degrees(np.arccos(np.clip(np.abs(np.einsum('ij,ij->i', tr, p.A)), 0, 1)))
        for b in range(len(c)):
            out.append((c[b, 0], c[b, 1], ang[b], p.pc.btype[b]))
    return np.array(out)


# ----------------------------------------------------------------------------- validation

def validate(rows, outdir):
    """Check the port on one native sPHENIX sector pair (both halves): clearance between neighbouring blocks and
    LG frusta, and the ray trace from the sPHENIX IP (expect ~uniform depth with thin cracks)."""
    V = np.array([[[r[f'v{i}{c}'] for c in 'xyz'] for i in range(8)] for r in rows])
    A = np.array([[r['ax'], r['ay'], r['az']] for r in rows])
    F = lg_frustum(V, A, np.array([r['LG'] for r in rows]), np.array([r['LG_taper'] for r in rows]))
    cen = V.mean(1)
    pi, qi = [], []
    for i in range(len(V)):
        for j in range(i + 1, len(V)):
            if np.linalg.norm(cen[i] - cen[j]) < 8.0:
                pi.append(i)
                qi.append(j)
    sep = separation(V[pi], V[qi])
    sepf = np.minimum(separation(F[pi], V[qi]), separation(F[qi], V[pi]))
    sepff = separation(F[pi], F[qi])
    lines = ["# Validation on one native sPHENIX sector pair (192 blocks, both halves)", "",
             f"- neighbour block pairs (centres < 8 cm): {len(sep)}; SAT separation min {sep.min():.4f} cm, "
             f"median {np.median(sep):.4f} cm; pairs overlapping by > 0.001 cm: {(sep < -0.001).sum()} "
             f"(sPHENIX assembly_spacing 0.019 cm)",
             f"- LG frustum vs neighbour block: min {sepf.min():.4f} cm; LG frustum vs neighbour LG frustum: min {sepff.min():.4f} cm"]
    r0 = 97.0
    phis = np.radians(np.linspace(-15.0, 3.0, 181))
    zs = np.linspace(-150, 150, 601)
    PH, ZZ = np.meshgrid(phis, zs)
    D = np.stack([np.tan(PH.ravel()) * r0, np.full(PH.size, r0), ZZ.ravel()], 1)
    D /= np.linalg.norm(D, axis=1)[:, None]
    path = trace(V, np.zeros(3), D, cone_deg=5.0) / X0
    xa = D[:, 0] / D[:, 1] * r0
    za = D[:, 2] / D[:, 1] * r0
    # sector-pair interior as seen from the IP: between the outermost block LG-face corners, minus 1 cm
    fx = V[:, :4, 0] / V[:, :4, 1] * r0
    inner = (xa > fx.min() + 1) & (xa < fx.max() - 1) & (np.abs(za) < 130) & (np.abs(za) > 2)
    p = path[inner]
    lines.append(f"- rays from the sPHENIX IP inside the sector pair (|z| 2..130 cm at r = 97): {inner.sum()}; absorber median "
                 f"{np.median(p):.1f} X0, 1 % quantile {np.percentile(p, 1):.1f} X0, fraction < 10 X0 {(p < 10).mean():.4f}, "
                 f"no absorber {(p == 0).mean():.4f}")
    lines.append("")
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(13, 4.5))
    sc = ax.scatter(za, xa, c=np.clip(path, 0, 30), s=1.5, marker='s', vmin=0, vmax=30)
    fig.colorbar(sc, label='absorber along ray (X0)')
    ax.set_xlabel('z at r = 97 cm (cm)')
    ax.set_ylabel('azimuthal x at r = 97 cm (cm)')
    ax.set_title('native sPHENIX sector pair seen from its IP (check of the port and the tracer)')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, 'validate_native_sector_pair.png'), dpi=110)
    plt.close(fig)
    return lines


# ----------------------------------------------------------------------------- report

def report(name, orient, envelope, placed, used, X, Y, path, rtype, inc, outdir):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection

    R = np.hypot(X, Y)
    inann = (R > RMIN) & (R < RMAX)
    lx0 = path / X0
    allp = np.concatenate([p.pts() for p in placed])
    cen = np.concatenate([p.V.mean(1) for p in placed])
    rc = np.hypot(cen[:, 0], cen[:, 1]) * L / (cen[:, 2] - ZT)
    vv = np.concatenate([p.V.reshape(-1, 3) for p in placed])
    rv = np.hypot(vv[:, 0], vv[:, 1]) * L / (vv[:, 2] - ZT)
    notes = used.pop('_notes', [])
    used.pop('_rowcut_leftovers', None)
    btypes = np.concatenate([p.pc.btype for p in placed])
    by_type = [int((btypes == kk).sum()) // 16 for kk in range(1, 7)]
    over = {s: v for s, v in used.items() if v > NSTOCK}
    nblk = len(btypes)
    nA = sum(len(p.pc.btype) // 16 for p in placed if (p.pc.orient == 'front') != getattr(placed, 'turned', False))
    tag = f'{name}_readout{orient}_{envelope}' + ('' if GAP == 0.5 else f'_gap{GAP:g}')
    a = lx0[inann]
    b = lx0[(R > RMIN + 10) & (R < RMAX - 10)]
    lines = [
        f"## {name}, readout {orient}, envelope {envelope}, gap {GAP:g} cm",
        "",
        f"- pieces (4-block groups) {nblk // 16} ({nA} with the SiPM end facing the target), blocks {nblk}, readout channels {4 * nblk}",
        *notes,
        f"- pieces per type 1..6: {by_type}; (type, side) over the stock of {NSTOCK}: {over if over else 'none'}",
        f"- z used: {allp[:, 2].min():.1f} .. {allp[:, 2].max():.1f} cm (old EC {ZF:.1f} .. {ZEND_OLD:.1f})",
        f"- block corners projected to z = ZF: R {rv.min():.1f} .. {rv.max():.1f} cm (annulus {RMIN:.0f} .. {RMAX:.0f}); "
        f"blocks with projected centre R < {RMIN:.0f}: {(rc < RMIN).sum()}, R > {RMAX:.0f}: {(rc > RMAX).sum()}",
        (f"- sector boxes ({BOX}): {sum(len(p.B) for p in placed)}; box z {min(p.B[..., 2].min() for p in placed if len(p.B)):.1f} .. "
         f"{max(p.B[..., 2].max() for p in placed if len(p.B)):.1f} cm; max physical radius of a box corner "
         f"{max(np.hypot(p.B[..., 0], p.B[..., 1]).max() for p in placed if len(p.B)):.1f} cm, min "
         f"{min(np.hypot(p.B[..., 0], p.B[..., 1]).min() for p in placed if len(p.B)):.1f} cm"
         if any(len(p.B) for p in placed) else f"- sector boxes: none (--box {BOX})"),
        f"- physical radius of block / LG corners: max {np.hypot(allp[:, 0], allp[:, 1]).max():.1f} cm (limit RPHYS {RPHYS:g}, "
        f"magnet endcap at 270); blocks with a corner beyond RPHYS: "
        f"{(np.hypot(*np.concatenate([p.V for p in placed])[..., :2].transpose(2, 0, 1)).max(1) > RPHYS).sum()}",
        f"- {inann.sum()} uniformly random rays from the target over the annulus: absorber median {np.median(a):.1f} X0; "
        f"no absorber {(a == 0).mean():.3f}; < 5 X0 {(a < 5).mean():.3f}; < 10 X0 {(a < 10).mean():.3f}; "
        f"< 15 X0 {(a < 15).mean():.3f}",
        f"- interior band R {RMIN + 10:.0f}..{RMAX - 10:.0f} cm (edges excluded): no absorber {(b == 0).mean():.3f}; "
        f"< 5 X0 {(b < 5).mean():.3f}; < 10 X0 {(b < 10).mean():.3f}",
        f"- incidence (track vs fiber axis) per block: median {np.median(inc[:, 2]):.1f} deg, "
        f"10-90 % {np.percentile(inc[:, 2], 10):.1f}-{np.percentile(inc[:, 2], 90):.1f} deg, max {inc[:, 2].max():.1f} deg; "
        f"blocks < 1 deg: {(inc[:, 2] < 1).mean():.3f}",
    ]
    lines.append(f"- blocks used: {nblk} of the 6144 sPHENIX blocks ({nblk / 6144:.0%})")
    for k in range(1, 7):
        s = inc[inc[:, 3] == k]
        dk = lx0[inann & (rtype == k)]
        if len(s):
            lines.append(f"  - type {k}: {len(s) // 16} pieces, incidence median {np.median(s[:, 2]):.1f}, max {s[:, 2].max():.1f} deg; "
                         f"rays mainly in this type: {len(dk)}, depth median {np.median(dk):.1f} X0, < 15 X0 {(dk < 15).mean():.3f}, "
                         f"< 10 X0 {(dk < 10).mean():.3f}")
    lines.append("")

    cmap = plt.get_cmap('tab10')
    fig, ax = plt.subplots(1, 3, figsize=(22, 7.2))
    polys, cols, ec = [], [], []
    for p in placed:
        for b in range(len(p.V)):
            v = p.V[b]
            s = L / (v[:, 2] - ZT)
            polys.append(hull2d(np.stack([v[:, 0] * s, v[:, 1] * s], 1)))
            cols.append(cmap(p.pc.btype[b] - 1))
            ec.append('k' if p.pc.orient == 'front' else 'w')
    ax[0].add_collection(PolyCollection(polys, facecolors=cols, edgecolors=ec, linewidths=0.15))
    for m in getattr(placed, 'star', ()):
        sc_ = L / (m['z0'] - ZT)
        ax[0].add_patch(plt.Rectangle(((m['cx'] - STAR_FACE / 2) * sc_, (m['cy'] - STAR_FACE / 2) * sc_), STAR_FACE * sc_,
                                      STAR_FACE * sc_, fc='#2e8b57', ec='k', lw=0.3))
    ax[0].set_title(f'{tag}: blocks seen from the target (colour = piece type 1..6;\n'
                    'black edges = SiPM facing target, white = SiPM downstream)')
    sc = ax[1].scatter(X, Y, c=np.clip(lx0, 0, 30), s=0.4, marker='.', cmap='viridis', vmin=0, vmax=30, linewidths=0)
    fig.colorbar(sc, ax=ax[1], label='absorber along the track from the target (X0, clipped at 30)')
    ax[1].set_title('absorber path length')
    sc = ax[2].scatter(inc[:, 0], inc[:, 1], c=inc[:, 2], s=5, cmap='plasma', vmin=0, vmax=40)
    fig.colorbar(sc, ax=ax[2], label='track vs fiber axis (deg)')
    ax[2].set_title('incidence angle per block (at block centre)')
    for a_ in ax:
        for r in (RMIN, RMAX):
            a_.add_patch(plt.Circle((0, 0), r, fill=False, color='r', lw=1.0))
        a_.set_aspect('equal')
        a_.set_xlim(-RMAX - 45, RMAX + 45)
        a_.set_ylim(-RMAX - 45, RMAX + 45)
        a_.set_xlabel('X (cm)')
        a_.set_ylabel('Y (cm)')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f'{tag}_front.png'), dpi=110)
    plt.close(fig)

    fig, ax = plt.subplots(2, 1, figsize=(17, 11))
    ycs = sorted({round(p.t[1], 1) for p in placed if p.t[1] < 0}, key=lambda y: abs(y + RMIN + 40))
    yb = ycs[0]
    for p in [p for p in placed if abs(p.t[1] - yb) < 3]:
        for b in range(0, len(p.V), 4):
            ax[0].fill(*hull2d(p.V[b][:, [0, 2]]).T, color=cmap(p.pc.btype[b] - 1), alpha=0.75, ec='k', lw=0.3)
            ax[0].fill(*hull2d(p.F[b][:, [0, 2]]).T, color='0.6', ec='k', lw=0.3)
    for p in [p for p in placed if p.proj(0).min() < 30 and p.proj(0).max() > 10]:
        for b in range(4):
            ax[1].fill(*hull2d(p.V[b][:, [1, 2]]).T, color=cmap(p.pc.btype[b] - 1), alpha=0.75, ec='k', lw=0.3)
            ax[1].fill(*hull2d(p.F[b][:, [1, 2]]).T, color='0.6', ec='k', lw=0.3)
    for a_, lab in zip(ax, ('X', 'Y')):
        for u in np.linspace(-RMAX, RMAX, 23):
            a_.plot([u * (ZF - 25 - ZT) / L, u * (ZEND_OLD + 5 - ZT) / L], [ZF - 25, ZEND_OLD + 5], 'r-', lw=0.4)
        a_.axhline(ZF, color='b', lw=0.6)
        a_.axhline(ZEND_OLD, color='b', lw=0.6, ls='--')
        a_.set_aspect('equal')
        a_.set_xlim(-RMAX - 45, RMAX + 45)
        a_.set_ylim(ZF - 25, ZEND_OLD + 5)
        a_.set_xlabel(f'{lab} (cm)')
        a_.set_ylabel('z (cm)')
    ax[0].set_title(f'{tag} top view (XZ), bar near Y = {yb:.0f} cm, one phi column; grey = light guides + SiPM; '
                    'red = tracks; blue = old EC z range')
    ax[1].set_title(f'{tag} side view (YZ), pieces at projected X 10..30 cm, first eta row of each')
    fig.tight_layout()
    fig.savefig(os.path.join(outdir, f'{tag}_views.png'), dpi=110)
    plt.close(fig)

    star = getattr(placed, 'star', ())
    fn_star = os.path.join(outdir, f'{tag}_star.csv')
    if len(star):
        with open(fn_star, 'w', newline='') as fo:
            w = csv.writer(fo)
            w.writerow(['corner', 'cx', 'cy', 'z0', 'z1', 's0', 's1'])
            for m in star:
                w.writerow([m['corner']] + [f"{m[k]:.4f}" for k in ('cx', 'cy', 'z0', 'z1', 's0', 's1')])
    elif os.path.exists(fn_star):
        os.remove(fn_star)                          # a layout without STAR modules leaves no stale table
    with open(os.path.join(outdir, f'{tag}_pieces.csv'), 'w', newline='') as fo:
        w = csv.writer(fo)
        w.writerow(['type', 'half', 'turn_az', 'orient', 'tx', 'ty', 'tz'] + [f'R{i}{j}' for i in range(3) for j in range(3)]
                   + ['etas', 'label'])
        for p in placed:
            w.writerow([p.pc.k, p.pc.half, int(p.pc.turn), p.pc.orient] + [f'{v:.4f}' for v in p.t]
                       + [f'{v:.6f}' for v in p.R.ravel()] + [' '.join(map(str, p.pc.etas)), p.pc.label])
    return lines


def main(argv):
    csvpath, outdir = argv[0], argv[1]
    rest = argv[2:]
    global GAP
    global TOL, FAN, SETUP, ZT, ZF, RMIN, RMAX, ZEND_OLD, L, RPHYS, BOX
    global P3_H
    opts = {'--readout': 'back', '--gap': str(GAP), '--tol': str(TOL), '--fan': str(FAN),
            '--setup': SETUP, '--rphys': str(RPHYS), '--box': BOX, '--p3h': ''}
    for o in list(opts):
        if o in rest:
            i = rest.index(o)
            opts[o] = rest[i + 1]
            rest = rest[:i] + rest[i + 2:]
    GAP = float(opts['--gap'])
    assert opts['--readout'] in ('back', 'front'), opts['--readout']
    TOL = float(opts['--tol'])
    FAN = float(opts['--fan'])
    SETUP = opts['--setup'].upper()
    RPHYS = float(opts['--rphys'])
    BOX = opts['--box']
    P3_H = float(opts['--p3h']) if opts['--p3h'] else None     # P3 hole half-side, skips its search (e.g. 104)
    assert BOX in ('real', 'sim', 'none'), BOX
    ZT, ZF, RMIN, RMAX, ZEND_OLD = SETUPS[SETUP]
    L = ZF - ZT
    rows = load_blocks(csvpath)
    os.makedirs(outdir, exist_ok=True)
    if rest == ['validate']:
        out = validate(rows, outdir)
        fn = os.path.join(outdir, 'validate_native_sector_pair.md')
        open(fn, 'w').write('\n'.join(out) + '\n')
        print('\n'.join(out))
        return
    out = []
    for lay in rest or ['S1']:
        env = (f'tol{TOL:g}' if lay.startswith('S') else 'pw') + ('' if BOX == 'none' else f'_box{BOX}')
        placed, used = build(rows, lay, opts['--readout'])
        X, Y, path, rtype = trace_annulus(placed)
        new = report(lay, opts['--readout'], env, placed, used, X, Y, path, rtype, incidence(placed), outdir)
        print('\n'.join(new), flush=True)
        out += new
    envs = f"tol{TOL:g}" if all(r.startswith('S') for r in rest) else 'pw' if all(r.startswith('P') for r in rest) \
        else 'mixed'
    envs += '' if BOX == 'none' else f'_box{BOX}'
    fn = os.path.join(outdir, f"summary_readout{opts['--readout']}_{envs}_gap{GAP:g}_{'_'.join(rest)}.md")
    hdr = [f"# Layout study (generated by layout_study.py {' '.join(argv[2:])})", "",
           f"{SETUP} FA: target z = {ZT}, front z = {ZF}, annulus R {RMIN:.0f}-{RMAX:.0f} cm, X0 = {X0} cm, "
           f"gap {GAP} cm" + (f" between sector boxes ({BOX} box)." if BOX != 'none' else "."), ""]
    open(fn, 'w').write('\n'.join(hdr + out) + '\n')


if __name__ == '__main__':
    main(sys.argv[1:])
