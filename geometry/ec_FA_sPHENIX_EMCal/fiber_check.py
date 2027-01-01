#!/usr/bin/env python3
"""Check the generated fibers of solid_sphenix_emcal (host python3 with numpy):
  python3 -I fiber_check.py <variation>      reads solid_sphenix_emcal__fiberdump_<variation>.txt + __parameters_<variation>.txt
Per block original (side, row):
  - 2668 fibers, 667 per tower (2 x 2 sub-towers of 46 x 29 lattice sites);
  - fiber axis end points at least the fiber outer radius from the block side faces, and at least
    r_out x sin(angle between fiber and face normal) from the end faces (the end disk must not poke out;
    sPHENIX pulls the ends back by r_out / 2);
  - the minimum distance between fiber axes (closest approach of segments) >= 2 x fiber outer radius;
  - fiber volume fraction of the block (sPHENIX ~0.186) and the block mass against the analytic value.
"""
import os
import sys
from collections import defaultdict

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import sphenix_emcal_geom as sg  # noqa: E402

TRAP = ('pDz', 'pTheta', 'pPhi', 'pDy1', 'pDx1', 'pDx2', 'pAlp1', 'pDy2', 'pDx3', 'pDx4', 'pAlp2')
RHO_ABS, RHO_CORE, RHO_CLAD = 12.18, 1.05, 1.19      # g/cm3: Spacal_W_Epoxy, G4_POLYSTYRENE, G4_PLEXIGLASS


def planes(V):
    """outward face planes (n, d) of a convex 8-vertex solid"""
    faces = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 4, 5), (2, 3, 6, 7), (0, 2, 4, 6), (1, 3, 5, 7)]
    c = V.mean(0)
    out = []
    for f in faces:
        P = V[list(f)]
        n = np.cross(P[1] - P[0], P[2] - P[0])
        if np.linalg.norm(n) < 1e-12:
            n = np.cross(P[3] - P[0], P[2] - P[0])
        n /= np.linalg.norm(n)
        if n @ (P[0] - c) < 0:
            n = -n
        out.append((n, n @ P.mean(0)))
    return out


def trap_volume(V):
    """volume of the convex hexahedron (split into tetrahedra from its centre)"""
    c = V.mean(0)
    faces = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    vol = 0.0
    for f in faces:
        a, b, cc, d = (V[i] for i in f)
        for t in ((a, b, cc), (a, cc, d)):
            vol += abs(np.dot(t[0] - c, np.cross(t[1] - c, t[2] - c))) / 6
    return vol


def seg_min_dist(P0, U, L):
    """min distance between all pairs of segments P0 + s U, s in [-L/2, L/2] (U unit, same L), coarse-to-fine:
    neighbours found from the mid points, then exact closest approach for the near pairs"""
    n = len(P0)
    best = np.inf
    mids = P0
    for i in range(n):
        d = np.linalg.norm(mids - mids[i], axis=1)
        d[i] = np.inf
        for j in np.nonzero(d < 0.2)[0]:
            if j < i:
                continue
            # closest approach of two segments
            w0 = P0[i] - P0[j]
            a, b, c = U[i] @ U[i], U[i] @ U[j], U[j] @ U[j]
            dd, e = U[i] @ w0, U[j] @ w0
            den = a * c - b * b
            s = np.clip((b * e - c * dd) / den if den > 1e-14 else 0.0, -L / 2, L / 2)
            t = np.clip((a * e - b * dd) / den if den > 1e-14 else e / c, -L / 2, L / 2)
            s = np.clip((b * t - dd) / a, -L / 2, L / 2)
            best = min(best, np.linalg.norm(w0 + s * U[i] - t * U[j]))
    return best


def main(var):
    os.chdir(os.path.dirname(os.path.abspath(__file__)))
    P = {}
    for line in open(f'solid_sphenix_emcal__parameters_{var}.txt'):
        f = [x.strip() for x in line.split('|')]
        P[f[0]] = float(f[1])
    r_out, r_core = P['fiber_outer_r'], P['fiber_core_r']
    fib = defaultdict(list)
    for line in open(f'solid_sphenix_emcal__fiberdump_{var}.txt'):
        t = line.split()
        fib[(t[0], int(t[1]))].append([int(t[2]), int(t[3])] + [float(x) for x in t[4:11]])
    ok = True
    print(f'{"block":7s} {"fibers":>6s} {"per tower":>17s} {"margin min (cm)":>15s} {"axis dist min":>13s} '
          f'{"fiber frac":>10s} {"mass (g)":>9s}')
    for (tag, row), F in sorted(fib.items()):
        A = np.array([f[2:] for f in F])
        cen, vec, L = A[:, 0:3], A[:, 3:6], A[0, 6]
        towers = np.bincount([f[1] for f in F], minlength=5)[1:]
        k = f'blk{tag}{row:02d}'
        V = sg.trap_vertices(*[P[f'{k}_{q}'] for q in TRAP])
        ends = np.concatenate([cen - vec / 2, cen + vec / 2])
        U = vec / np.linalg.norm(vec, axis=1)[:, None]
        Ue = np.concatenate([U, U])
        pl = planes(V)
        side = min((d - ends @ n).min() for n, d in pl[2:]) - r_out            # margin beyond r_out
        endm = min(((d - ends @ n) - r_out * np.sqrt(np.clip(1 - (Ue @ n) ** 2, 0, 1))).min() for n, d in pl[:2])
        dmin = min(side, endm)
        amin = seg_min_dist(cen, U, L)
        vol = trap_volume(V)
        vfib = len(F) * np.pi * r_out ** 2 * L
        frac = vfib / vol
        mass = (vol - vfib) * RHO_ABS + len(F) * np.pi * L * (r_core ** 2 * RHO_CORE + (r_out ** 2 - r_core ** 2) * RHO_CLAD)
        good = len(F) == 2668 and all(towers == 667) and dmin >= -1e-9 and amin >= 2 * r_out - 1e-9
        ok &= good
        print(f'{tag}{row:02d}    {len(F):6d} {str(list(towers)):>17s} {dmin:15.4f} {amin:13.4f} {frac:10.4f} {mass:9.1f}'
              + ('' if good else '   <-- FAIL'))
    print('ALL OK' if ok else 'FAIL')


if __name__ == '__main__':
    main(sys.argv[1] if len(sys.argv) > 1 else 'sector')
