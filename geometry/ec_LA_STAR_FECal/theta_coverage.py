#!/usr/bin/env python3
"""Theta coverage of the L2 LAEC for straight tracks from a point vertex (default the He3 target centre, z = -350 cm):
for each theta, the fraction of phi whose track crosses scintillator/lead, and the Pb/scint depth along the track in X0
(X0eff 2.06 cm of the stack). Tower faces from solid_star_fecal__parameters_L2.txt; plates and gaps count as no absorber.
Usage (host python3 with numpy, from this folder):  python3 -I theta_coverage.py [z_vertex_cm]
"""
import sys
import numpy as np
p = {}
for line in open('solid_star_fecal__parameters_L2.txt'):
    k, v = [s.strip() for s in line.split('|')[:2]]; p[k] = float(v)
n = int(p['nmodule']); pt = p['tower_pitch']; h = p['tower_dx']/2
tx, ty = [], []
for m in range(1, n+1):
    for sx, sy in [(-1,-1),(1,-1),(-1,1),(1,1)]:
        tx.append(p[f'mod{m}_x'] + sx*pt/2); ty.append(p[f'mod{m}_y'] + sy*pt/2)
tx, ty = np.array(tx), np.array(ty)
z1 = p['z_front'] + p['dz_loop'] + p['dz_steel'] + p['dz_plastic']; z2 = z1 + p['dz_stack']
ZV = float(sys.argv[1]) if len(sys.argv) > 1 else -350.0; X0 = 2.06
zs = np.arange(z1, z2, 0.05) + 0.025
phis = np.radians(np.arange(0, 360, 0.25))
# simpler: vectorized against all towers in chunks
def depth(theta):
    t = np.tan(theta)
    R = (zs - ZV) * t                      # radius at each z
    res = []
    for ph in phis:
        x = R*np.cos(ph); y = R*np.sin(ph)
        ins = np.zeros(len(zs), bool)
        # candidate towers near the track's radial range
        for i in np.nonzero((np.abs(tx*np.cos(ph)+ty*np.sin(ph) - R.mean()) < 20) & (np.abs(-tx*np.sin(ph)+ty*np.cos(ph)) < 5))[0]:
            ins |= (np.abs(x - tx[i]) <= h) & (np.abs(y - ty[i]) <= h)
        res.append(ins.sum() * 0.05 / np.cos(theta) / X0)
    return np.array(res)
print("vertex z %.1f cm; " % ZV, end=""); print("stack z %.3f to %.3f; R at stack front = (z1 - z_vertex) tan(theta)" % (z1, z2))
print("theta | R at stack front | fraction of phi: hit absorber | >= 10 X0 | >= 16 X0 | median X0")
for th in np.arange(11, 28.01, 0.5):
    d = depth(np.radians(th))
    print("%5.1f | %6.1f | %.3f | %.3f | %.3f | %.1f" % (th, (z1-ZV)*np.tan(np.radians(th)), (d>0).mean(), (d>=10).mean(), (d>=16).mean(), np.median(d)))
