#!/usr/bin/env python3
"""sPHENIX 2023 barrel EMCal: rebuild one sector pair's blocks (192, both z halves) and light guides (LG) from the production XML.

Ports PHG4FullProjTiltedSpacalDetector::Construct_AzimuthalSeg / Construct_LightGuide
(coresoftware 4bd192f) with the radius/thickness overrides of macros/common/G4_CEmc_Spacal.C.

Usage: python3 -I sphenix_emcal_geom.py sphenix_ref/cemc_geoparams-0-0-4294967295-1673617702.xml module/
Writes module/sphenix_sector_pair_blocks.csv (one row per block, sPHENIX frame, cm) and prints checks.

sPHENIX frame: z = beam, y = radial (sector centred on +y), x = azimuthal.
"""
import csv
import math
import os
import re
import sys

import numpy as np


def read_xml(path):
    t = open(path).read()
    pairs = re.findall(r'<string v="([^"]*)"/>\s*<(?:Double_t|Int_t|string) v="([^"]*)"/>', t)
    glob, towers = {}, {}
    for k, v in pairs:
        m = re.match(r'sector_tower_map\[(\d+)\]\.(\w+)', k)
        if m:
            towers.setdefault(int(m.group(1)), {})[m.group(2)] = v
        else:
            glob[k] = v
    return glob, towers


def rx(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[1, 0, 0], [0, c, -s], [0, s, c]])


def rz(a):
    c, s = math.cos(a), math.sin(a)
    return np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])


def trap_vertices(dz, th, ph, dy1, dx1, dx2, al1, dy2, dx3, dx4, al2):
    """G4Trap corner points (G4Trap::MakePlanes ordering): 0-3 at -dz, 4-7 at +dz."""
    tc, ts = math.tan(th) * math.cos(ph), math.tan(th) * math.sin(ph)
    ta1, ta2 = math.tan(al1), math.tan(al2)
    return np.array([
        [-dz * tc - dy1 * ta1 - dx1, -dz * ts - dy1, -dz],
        [-dz * tc - dy1 * ta1 + dx1, -dz * ts - dy1, -dz],
        [-dz * tc + dy1 * ta1 - dx2, -dz * ts + dy1, -dz],
        [-dz * tc + dy1 * ta1 + dx2, -dz * ts + dy1, -dz],
        [+dz * tc - dy2 * ta2 - dx3, +dz * ts - dy2, +dz],
        [+dz * tc - dy2 * ta2 + dx3, +dz * ts - dy2, +dz],
        [+dz * tc + dy2 * ta2 - dx4, +dz * ts + dy2, +dz],
        [+dz * tc + dy2 * ta2 + dx4, +dz * ts + dy2, +dz],
    ])


def azimuth_geoms(g, radius, thickness):
    """Port of the 'basic tilt geometry' + 'blocks azimuthal segmentation' part of Construct_AzimuthalSeg."""
    nsec = int(g['azimuthal_n_sec'])
    tilt = float(g['azimuthal_tilt'])
    nphi = int(g['max_phi_bin_in_sec'])
    side = float(g['sidewall_thickness']) + float(g['sidewall_outer_torr']) + 2 * float(g['assembly_spacing'])
    rmax = radius + thickness
    half_chord_backend = rmax * math.tan(math.pi / nsec) + abs(thickness * 0.5 * math.tan(tilt))
    reduced_outer_radius = math.sqrt(rmax ** 2 - half_chord_backend ** 2)
    depth = reduced_outer_radius - radius
    center = 0.5 * (reduced_outer_radius + radius)
    hhw = center * math.tan(math.pi / nsec)
    w1 = math.tan(tilt - math.pi / nsec) * depth * 0.5
    w2 = math.tan(tilt + math.pi / nsec) * depth * 0.5
    e1 = math.atan2(w1, depth * 0.5)
    e2 = math.atan2(w2, depth * 0.5)
    dang = (e2 - e1) / nphi
    b1 = hhw - side / math.cos(e1)
    b2 = hhw - side / math.cos(e2)
    ratio = sum(1 / math.cos(dang * (0.5 + sa) + e1) for sa in range(nphi))
    bhw = (b1 + b2) / ratio
    out, xe = [], b1
    for sa in range(nphi):
        ang = dang * (0.5 + sa) + e1
        xs = bhw / math.cos(ang)
        xc = xe - 0.5 * xs
        plen = bhw / 2. / math.tan(dang / 2.)
        out.append(dict(angle=ang, pcy=center - plen * math.cos(ang), pcx=xc + plen * math.sin(ang)))
        xe -= xs
    closure = abs(xe - (-b2))
    return out, closure, dict(depth=depth, center=center, dang=dang)


def main(xml, outdir):
    g, towers = read_xml(xml)
    # G4_CEmc_Spacal.C: radius 92 + 1.5 (electronics), thickness 22.5 - 1.5 - 0.5 (no_overlapp ~ 0 neglected)
    radius, thickness = 93.5, 20.5
    az, closure, info = azimuth_geoms(g, radius, thickness)
    print(f"azimuth closure {closure:.2e} cm (must be < assembly_spacing {g['assembly_spacing']})")
    print("azimuth bins: " + ", ".join(f"{math.degrees(a['angle']):.3f} deg" for a in az))

    rows = []
    for idx, t in sorted(towers.items()):
        f = {k: float(v) for k, v in t.items() if k != 'LightguideMaterial'}
        tid = int(f['id'])
        phi_bin, eta_row = tid % 10, tid // 10
        a = az[phi_bin]
        R = rz(a['angle']) @ rx(f['pRotationAngleX'])
        off = np.array([a['pcx'], a['pcy'], 0]) + rz(a['angle']) @ np.array([f['centralX'], f['centralY'], f['centralZ']])
        v = trap_vertices(f['pDz'], f['pTheta'], f['pPhi'], f['pDy1'], f['pDx1'], f['pDx2'], f['pAlp1'],
                          f['pDy2'], f['pDx3'], f['pDx4'], f['pAlp2'])
        vw = (R @ v.T).T + off
        axis = R @ np.array([0, 0, 1.])              # block +z (toward wide end)
        c_lgface = (vw[:4].mean(0))                  # -pDz face: narrow, LG side
        c_back = (vw[4:].mean(0))                    # +pDz face: wide, sawtooth side
        # light guide: thickness LightguideHeight on the -pDz side
        lg_out = c_lgface - axis * f['LightguideHeight']
        rows.append(dict(
            idx=idx, id=tid, eta_row=eta_row, phi_bin=phi_bin,
            cx=off[0], cy=off[1], cz=off[2],
            ax=axis[0], ay=axis[1], az=axis[2],
            polar_tilt_deg=math.degrees(math.atan2(axis[2], axis[1])),
            azim_tilt_deg=math.degrees(math.atan2(-axis[0], axis[1])),
            L=2 * f['pDz'], LG=f['LightguideHeight'], LG_taper=f['LightguideTaperRatio'],
            skin=f['ModuleSkinThickness'],
            front_w=2 * f['pDx1'], front_h=2 * f['pDy1'],
            back_w_lo=2 * f['pDx3'], back_w_hi=2 * f['pDx4'], back_h=2 * f['pDy2'],
            nfx=int(f['NFiberX']), nfy=int(f['NFiberY']),
            lgface_x=c_lgface[0], lgface_y=c_lgface[1], lgface_z=c_lgface[2],
            back_x=c_back[0], back_y=c_back[1], back_z=c_back[2],
            lgout_y=lg_out[1],
            rmin_vtx=min(np.hypot(vw[:, 0], vw[:, 1])), rmax_vtx=max(np.hypot(vw[:, 0], vw[:, 1])),
            zmin_vtx=vw[:, 2].min(), zmax_vtx=vw[:, 2].max(),
            **{f'v{i}{c}': vw[i][j] for i in range(8) for j, c in enumerate('xyz')},
            **{k: f[k] for k in ('pDz', 'pTheta', 'pPhi', 'pDy1', 'pDx1', 'pDx2', 'pAlp1', 'pDy2', 'pDx3', 'pDx4', 'pAlp2', 'pRotationAngleX',
                                 'centralX', 'centralY', 'centralZ')}))

    os.makedirs(outdir, exist_ok=True)
    out = os.path.join(outdir, 'sphenix_sector_pair_blocks.csv')
    with open(out, 'w', newline='') as fo:
        w = csv.DictWriter(fo, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: (f'{v:.6f}' if isinstance(v, float) else v) for k, v in r.items()})
    print(f"wrote {out}: {len(rows)} blocks")

    # ---- checks ----
    def fmt(x):
        return f"{x:8.3f}"
    print("\nblock radial range (vertices): %.3f - %.3f cm (enclosure %.1f - %.1f)" %
          (min(r['rmin_vtx'] for r in rows), max(r['rmax_vtx'] for r in rows), radius, radius + thickness))
    print("LG outer surface min radius ~ %.3f cm" % min(r['lgout_y'] for r in rows))
    half = [r for r in rows if r['cz'] > 0]
    erows = sorted(set(r['eta_row'] for r in half))
    print(f"sector (z>0): {len(half)} blocks, {len(erows)} eta rows, phi bins {sorted(set(r['phi_bin'] for r in half))}")
    print("sector z span (vertices): %.3f - %.3f cm" % (min(r['zmin_vtx'] for r in half), max(r['zmax_vtx'] for r in half)))
    print("\nper eta position (phi bin 0):  k  id  centre(y,z)  polar_tilt  azim_tilt  L  front(w x h)  back(w x h)")
    for k, e in enumerate(erows, 1):
        r = [x for x in half if x['eta_row'] == e and x['phi_bin'] == 0][0]
        print(f"{k:3d} {r['id']:5d} {fmt(r['cy'])} {fmt(r['cz'])} {fmt(r['polar_tilt_deg'])} {fmt(r['azim_tilt_deg'])} {fmt(r['L'])}"
              f"  {r['front_w']:.3f}x{r['front_h']:.3f}  {r['back_w_lo']:.3f}/{r['back_w_hi']:.3f}x{r['back_h']:.3f}")
    print("\npieces of 4 eta rows (z extent of vertices, LG face z extent):")
    for p in range(len(erows) // 4):
        sel = [x for x in half if x['eta_row'] in erows[4 * p:4 * p + 4]]
        print(f"  piece {p + 1}: z {min(x['zmin_vtx'] for x in sel):7.2f} .. {max(x['zmax_vtx'] for x in sel):7.2f}"
              f"  length {max(x['zmax_vtx'] for x in sel) - min(x['zmin_vtx'] for x in sel):6.2f} cm,"
              f" tilt {min(x['polar_tilt_deg'] for x in sel):5.1f}..{max(x['polar_tilt_deg'] for x in sel):5.1f} deg")
    # azimuthal width of the 4 phi blocks at front and back of an eta row 1
    r1 = [x for x in half if x['eta_row'] == erows[0]]
    xs_front = [x[f'v{i}x'] for x in r1 for i in range(4)]
    xs_back = [x[f'v{i}x'] for x in r1 for i in range(4, 8)]
    print("\nsector azimuthal width (eta row 1): LG face %.2f cm, back face %.2f cm" % (max(xs_front) - min(xs_front), max(xs_back) - min(xs_back)))
    # volume / fiber fraction
    r = half[0]
    nfib = r['nfx'] * r['nfy'] // 2
    fo_r = float(g['fiber_core_diameter']) / 2 + float(g['fiber_clading_thickness'])
    area = 0.25 * (r['front_w'] + 0.5 * (r['back_w_lo'] + r['back_w_hi'])) * (r['front_h'] + r['back_h'])
    print(f"fibers/block {nfib}, fiber outer r {fo_r:.4f} cm, mean block cross-section ~{area:.2f} cm2, "
          f"fiber area fraction ~{nfib * math.pi * fo_r ** 2 / area:.3f}")


if __name__ == '__main__':
    main(sys.argv[1], sys.argv[2])
