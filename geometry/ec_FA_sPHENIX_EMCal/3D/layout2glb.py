"""Layout piece table (layout_study.py) -> binary glTF (.glb), for layouts without a GEMC export yet.

    python3 -I 3D/layout2glb.py <pieces tag> <out.glb>      (run in the geometry folder)
    e.g. python3 -I 3D/layout2glb.py P3_readoutfront_pw_boxreal 3D/P3front.glb

Same look as a GEMC export through wrl2glb.py (same folder; --alpha sphSEC=0.3): blocks opaque grey (BLOCK_GREY), sector boxes translucent and coloured
by sPHENIX half (HALF_COLOURS: z > 0 blue, z < 0 orange), as the GEMC geometry (user, 2026-12-21);
STAR FECal modules in the hole corners (P2, P3) green, their stacks opaque. Light guides are left out, like the
_nofiber GEMC variations' export shows only blocks and boxes. Units cm -> m; SoLID frame as GEMC (y up, z beam).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)                                       # wrl2glb.py
sys.dont_write_bytecode = True                                 # no __pycache__ here
import layout_figs as lf  # noqa: E402
import layout_study as ls  # noqa: E402
from wrl2glb import write_glb  # noqa: E402

HALF_COLOURS = {1: (0x3a / 255, 0x6e / 255, 0xa5 / 255),    # z > 0 half: blue, GEMC box 3a6ea5
                -1: (0xd0 / 255, 0x8a / 255, 0x3a / 255)}   # z < 0 half (mirror image): orange, GEMC box d08a3a
BLOCK_GREY = (0x66 / 255, 0x66 / 255, 0x66 / 255)           # all blocks, GEMC 666666
BOX_ALPHA = 0.3                                             # sector boxes

STAR_RGB = (0x2e / 255, 0x8b / 255, 0x57 / 255)       # STAR FECal modules in the hole corners (as layout_figs.STAR_COLOUR)


def tris(S):
    """(n, 8, 3) hexahedra in G4Trap vertex order -> triangle positions (n*36, 3) and flat normals"""
    t = []
    for a, b, c, d in ls.FACE_V:                       # face vertices a, b, c, d: cyclic order a, b, d, c
        t += [S[:, [a, b, d]], S[:, [a, d, c]]]
    t = np.stack(t, 1).reshape(-1, 3, 3)
    n = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-12)
    return t.reshape(-1, 3), np.repeat(n, 3, axis=0)


def main(tag, dst):
    ls.SETUP = 'PVDIS'
    ls.ZT, ls.ZF, ls.RMIN, ls.RMAX, ls.ZEND_OLD = ls.SETUPS['PVDIS']
    ls.L = ls.ZF - ls.ZT
    ls.BOX = 'real' if 'boxreal' in tag else 'sim' if 'boxsim' in tag else 'none'
    lf.LAYDIR = 'layout/pvdis'
    rows = ls.load_blocks('module/sphenix_sector_pair_blocks.csv')
    groups = {}
    placed = lf.load_layout(rows, tag)
    for p in placed:
        groups.setdefault((*BLOCK_GREY, 1.0), []).append(tris(p.V / 100))
        if len(p.B):
            groups.setdefault((*HALF_COLOURS[int(p.pc.half)], BOX_ALPHA), []).append(tris(p.B / 100))
    star = getattr(placed, 'star', ())
    if len(star):                                       # STAR modules: the stack opaque (the readout space is air)
        groups.setdefault((*STAR_RGB, 1.0), []).append(tris(ls.star_stacks(star) / 100))
    write_glb(groups, dst, f'layout2glb.py ({tag})')
    print(f'{dst}: {len(placed)} sectors, {sum(len(p.V) for p in placed)} blocks, '
          f'{sum(len(p.B) for p in placed)} boxes, {len(star)} STAR modules, '
          f'{sum(len(q) for g in groups.values() for q, _ in g) // 3} triangles')


if __name__ == '__main__':
    main(*sys.argv[1:3])
