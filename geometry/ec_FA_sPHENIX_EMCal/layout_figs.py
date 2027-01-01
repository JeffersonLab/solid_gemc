#!/usr/bin/env python3
"""Figures for layout_pvdis.md, rebuilt from the piece tables written by layout_study.py (no re-packing).

Usage: python3 -I layout_figs.py [PVDIS]   (run in this folder)
  writes layout/pvdis/figs/*.png and module/figs/unit_sector*.png
"""
import csv
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import layout_study as ls  # noqa: E402

import matplotlib  # noqa: E402
matplotlib.use('Agg')
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.collections import PolyCollection  # noqa: E402

OUT = 'layout/pvdis/figs'
LAYDIR = 'layout/pvdis'
CMAP = plt.get_cmap('tab10')
# sector box outlines by sPHENIX half (user, 2026-12-21), the GEMC block colours: z > 0 blue, z < 0 (mirror) orange
HALF_EDGE = {1: '#3a6ea5', -1: '#d08a3a'}


def half_edge(p):
    return HALF_EDGE[int(p.pc.half)]
MRPC_Z = (433.585, 436.415)       # FA MRPC in the lite gcard (z = 435 +- 1.415 cm)
READOUT = 7.5                      # TDR Fig. 3.12: light guides + electronics + cables, cm


STAR_COLOUR = '#2e8b57'           # STAR FECal modules in the hole corners (P2, P3; user 2026-12-21)


def load_layout(rows, tag):
    """the placed pieces of a layout table, as ls.Layout with its STAR modules (<tag>_star.csv) if any"""
    pcs = {}
    placed = ls.Layout()
    for r in csv.DictReader(open(f'{LAYDIR}/{tag}_pieces.csv')):
        key = (int(r['type']), int(r['half']), bool(int(r['turn_az'])), r['orient'], r.get('etas', ''))
        if key not in pcs:
            etas = [int(e) for e in r['etas'].split()] if r.get('etas') else None
            pcs[key] = ls.Piece(rows, *key[:4], etas=etas, label=r.get('label', ''))
        R = np.array([float(r[f'R{i}{j}']) for i in range(3) for j in range(3)]).reshape(3, 3)
        placed.append(ls.Placed(pcs[key], R, (float(r['tx']), float(r['ty']), float(r['tz']))))
    fn = f'{LAYDIR}/{tag}_star.csv'
    if os.path.exists(fn):
        placed.star = [dict(corner=int(r['corner']), **{k: float(r[k]) for k in ('cx', 'cy', 'z0', 'z1', 's0', 's1')})
                       for r in csv.DictReader(open(fn))]
    placed.turned = 'readoutfront' in tag and all(p.pc.orient == 'back' for p in placed)   # front = back turned
    return placed


def star_rects(placed, project=True, mirror=False):
    """STAR module faces (upstream face) as rectangles: projected from the target onto the front plane, or true size"""
    out = []
    for m in getattr(placed, 'star', ()):
        s = ls.L / (min(m['z0'], m['z1']) - ls.ZT) if project else 1.0
        x = (-m['cx'] if mirror else m['cx'])
        out.append(plt.Rectangle(((x - ls.STAR_FACE / 2) * s, (m['cy'] - ls.STAR_FACE / 2) * s), ls.STAR_FACE * s,
                                 ls.STAR_FACE * s, fc=STAR_COLOUR, ec='k', lw=0.3))
    return out


def depth_image(placed, x0, x1, y0, y1, pix):
    xs = np.arange(x0 + pix / 2, x1, pix)
    ys = np.arange(y0 + pix / 2, y1, pix)
    X, Y = np.meshgrid(xs, ys)
    order = np.lexsort((np.floor(Y.ravel() / 5), np.floor(X.ravel() / 5)))
    D = np.stack([X.ravel(), Y.ravel(), np.full(X.size, ls.L)], 1)[order]
    D /= np.linalg.norm(D, axis=1)[:, None]
    p = np.empty(X.size)
    p[order] = ls.trace(np.concatenate([q.V for q in placed]), np.array([0, 0, ls.ZT]), D)
    if len(getattr(placed, 'star', ())):      # STAR stacks in sPHENIX-X0 units (ls.trace_annulus does the same)
        p[order] += ls.trace(ls.star_stacks(placed.star), np.array([0, 0, ls.ZT]), D, cone_deg=8.0) * ls.X0 / ls.STAR_X0
    return (p / ls.X0).reshape(X.shape)


def fig_unit(rows):
    """One native sector, one phi column, side view: the cut pieces 1-6."""
    fig, ax = plt.subplots(figsize=(14, 4.6))
    for r in rows:
        if r['phi_bin'] != 1 or r['cz'] < 0:
            continue
        V = np.array([[r[f'v{i}{c}'] for c in 'xyz'] for i in range(8)])
        A = np.array([r['ax'], r['ay'], r['az']])
        F = ls.lg_frustum(V[None], A[None], np.array([r['LG']]), np.array([r['LG_taper']]))[0]
        k = (int(r['eta_row']) - 101) // 4 + 1
        ax.fill(*ls.hull2d(V[:, [2, 1]]).T, color=CMAP(k - 1), alpha=0.8, ec='k', lw=0.4)
        ax.fill(*ls.hull2d(F[:, [2, 1]]).T, color='0.6', ec='k', lw=0.4)
    for k, zc in enumerate([10.8, 32.5, 54.8, 78.2, 103.6, 131.4], 1):
        ax.text(zc, 116, f'piece {k}', ha='center', color=CMAP(k - 1), fontsize=11, weight='bold')
    ax.annotate('to the sPHENIX IP\n(r = 0)', xy=(5, 92), xytext=(5, 85), ha='center', fontsize=9,
                arrowprops=dict(arrowstyle='<-'))
    ax.set_xlabel('z along the sector (cm)   ->  in SoLID this becomes X (along a bar)')
    ax.set_ylabel('radius r (cm)  ->  in SoLID: z (beam)')
    ax.set_title('Unit of the layout: one sPHENIX sector (one of its 4 phi columns), cut every 4 blocks into pieces 1-6.\n'
                 'Grey = light guides on the narrow block face, facing the IP (in SoLID: downstream by default, readout back). '
                 'Block tilt grows 0 -> 46 deg.')
    ax.set_aspect('equal')
    ax.set_xlim(-3, 152)
    ax.set_ylim(84, 121)
    fig.tight_layout()
    os.makedirs('module/figs', exist_ok=True)
    fig.savefig('module/figs/unit_sector.png', dpi=110)
    plt.close(fig)


def fig_sector_pair(rows):
    """A native sector pair with its two sector boxes: side view (one phi column) and end view. Boxes as lines."""
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(16, 5.2), gridspec_kw=dict(width_ratios=[5.2, 1]))
    sim = ls.sim_box_section()
    for r in rows:
        V = np.array([[r[f'v{i}{c}'] for c in 'xyz'] for i in range(8)])
        A = np.array([r['ax'], r['ay'], r['az']])
        F = ls.lg_frustum(V[None], A[None], np.array([r['LG']]), np.array([r['LG_taper']]))[0]
        eta = int(r['eta_row'])
        k = (eta - 101) // 4 + 1 if r['cz'] > 0 else (99 - eta) // 4 + 1
        if r['phi_bin'] == 1:
            a1.fill(*ls.hull2d(V[:, [2, 1]]).T, color=CMAP(k - 1), alpha=0.8, ec='k', lw=0.3)
            a1.fill(*ls.hull2d(F[:, [2, 1]]).T, color='0.6', ec='k', lw=0.3)
        if eta in (101, 124):
            a2.fill(*ls.hull2d(V[:, [0, 1]]).T, color=CMAP(k - 1), alpha=0.6, ec='k', lw=0.3)
            a2.fill(*ls.hull2d(F[:, [0, 1]]).T, color='0.6', ec='k', lw=0.3)
    r0, r1 = sim[:, 1].min(), sim[:, 1].max()
    for sg in (1, -1):
        z0, z1 = ls.BOX_SIM_Z
        a1.plot([sg * z0, sg * z1, sg * z1, sg * z0, sg * z0], [r0, r0, r1, r1, r0], 'k-', lw=1.3,
                label='box in the sPHENIX simulation (149.4 cm, R 93.5-113.3)' if sg > 0 else None)
        z0, z1 = ls.BOX_REAL_Z
        q0, q1 = ls.BOX_REAL_R
        a1.plot([sg * z0, sg * z1, sg * z1, sg * z0, sg * z0], [q0, q0, q1, q1, q0], 'r--', lw=1.3,
                label='real box: 67.5" = 171.5 cm (slide 6); depth: TDR envelope R 90-115.6 incl. rails' if sg > 0 else None)
        a1.text(sg * 75, 121.5, 'sector (z > 0 half)' if sg > 0 else 'sector (z < 0 half, mirror image)',
                ha='center', fontsize=10)
    for k, zc in enumerate([10.8, 32.5, 54.8, 78.2, 103.6, 131.4], 1):
        for sg in (1, -1):
            a1.text(sg * zc, 117.3, str(k), ha='center', color=CMAP(k - 1), fontsize=10, weight='bold')
    a1.axvline(0, color='0.4', lw=0.6, ls=':')
    a1.text(-172, 80, 'sPHENIX IP (r = 0) is below', fontsize=9, va='center')
    a1.set_xlabel('z (cm)  ->  in SoLID: X along a bar')
    a1.set_ylabel('radius r (cm)  ->  in SoLID: z (beam)')
    a1.set_title('A sector pair = two sectors joined at eta = 0 (z = 0), each in its own box.\n'
                 'Side view, one phi column; colours = pieces 1-6, grey = light guides')
    a1.legend(loc='upper center', bbox_to_anchor=(0.5, -0.26), fontsize=9, ncol=2)
    a1.set_aspect('equal')
    a1.set_xlim(-176, 176)
    a1.set_ylim(76, 126)
    a2.fill(*np.vstack([sim, sim[:1]]).T, fill=False, ec='k', lw=1.3)
    t = math.tan(math.pi / 32)
    q0, q1 = ls.BOX_REAL_R
    a2.plot([-q0 * t, q0 * t, q1 * t, -q1 * t, -q0 * t], [q0, q0, q1, q1, q0], ':', color='0.5', lw=1.0)
    rb = ls.box_solid('real', 1)[[0, 1, 3, 2, 0]]
    a2.plot(rb[:, 0], rb[:, 1], 'r--', lw=1.3)
    a2.set_xlabel('azimuthal x (cm)')
    a2.set_title('end view, rows 1 and 24; black: sim. box,\nred: real box used (tilted), grey: TDR wedge', fontsize=8)
    a2.set_aspect('equal')
    a2.set_ylim(76, 126)
    fig.tight_layout()
    fig.savefig('module/figs/unit_sector_pair.png', dpi=110)
    plt.close(fig)


def lim(placed):
    """half-width of a front-view panel: the annulus + 45 cm, or the projected extent of blocks and boxes + 5 cm"""
    e = ls.RMAX + 45
    for p in placed:
        q = p.ext_pts()
        s = ls.L / (q[:, 2] - ls.ZT)
        e = max(e, np.abs(q[:, :2] * s[:, None]).max() + 5)
    return e


def draw_blocks(ax, placed, legend=True):
    """blocks projected from the target onto the front plane, coloured by piece type"""
    polys, cols, ec = [], [], []
    for p in placed:
        for b in range(len(p.V)):
            v = p.V[b]
            s = ls.L / (v[:, 2] - ls.ZT)
            polys.append(ls.hull2d(np.stack([v[:, 0] * s, v[:, 1] * s], 1)))
            cols.append(CMAP(p.pc.btype[b] - 1))
            ec.append('k' if (p.pc.orient == 'front') != getattr(placed, 'turned', False) else 'w')
    ax.add_collection(PolyCollection(polys, facecolors=cols, edgecolors=ec, linewidths=0.12))
    for r in star_rects(placed):
        ax.add_patch(r)
    boxes, bec = [], []
    for p in placed:
        for v in p.B:
            s = ls.L / (v[:, 2] - ls.ZT)
            boxes.append(ls.hull2d(np.stack([v[:, 0] * s, v[:, 1] * s], 1)))
            bec.append(half_edge(p))
    if boxes:
        ax.add_collection(PolyCollection(boxes, facecolors='none', edgecolors=bec, linewidths=1.0))
    if not legend:
        return
    if boxes:
        ax.plot([], [], '-', color=HALF_EDGE[1], lw=1.2, label='sector box, z > 0 half')
        ax.plot([], [], '-', color=HALF_EDGE[-1], lw=1.2, label='sector box, z < 0 half (mirror)')
    for k in range(1, 7):
        ax.plot([], [], 's', color=CMAP(k - 1), label=f'piece type {k}')
    if len(getattr(placed, 'star', ())):
        ax.plot([], [], 's', color=STAR_COLOUR, label=f'STAR FECal module ({len(placed.star)})')
    ax.legend(loc='upper right', fontsize=8, framealpha=0.9)


def fig_patterns(rows, items, name):
    """block patterns of several layouts side by side (no depth map, no run labels)"""
    fig, ax = plt.subplots(1, len(items), figsize=(7.2 * len(items), 7.6))
    for a, (tag, title) in zip(ax, items):
        placed = load_layout(rows, tag)
        draw_blocks(a, placed, legend=False)
        for r in (ls.RMIN, ls.RMAX):
            a.add_patch(plt.Circle((0, 0), r, fill=False, color='r', lw=1.0))
        a.set_aspect('equal')
        e = lim(placed)
        a.set_xlim(-e, e)
        a.set_ylim(-e, e)
        a.set_xlabel('X (cm)')
        a.set_ylabel('Y (cm)')
        a.set_title(title, fontsize=12)
    fig.suptitle('Seen from the target (projected to the front plane). Outlines: sector boxes, blue z > 0 / orange z < 0 sPHENIX half; fill: pieces 1-6 '
                 '(block tilt 0 -> 46 deg); red: R 100 and 250 cm', fontsize=11)
    fig.tight_layout()
    fig.savefig(f'{OUT}/{name}.png', dpi=90)
    plt.close(fig)


DEPTH_X = 4.0                      # 3D views: beam direction stretched by this factor


def fig_views3d(layouts, name):
    """3D views of several layouts: from upstream and from downstream (the block faces on that side), boxes as wireframes"""
    from mpl_toolkits.mplot3d.art3d import Line3DCollection, Poly3DCollection
    zc = 0.5 * (ls.ZF + ls.ZEND_OLD)
    fig = plt.figure(figsize=(7 * len(layouts), 13))
    for row, (azim, elev, up, lab) in enumerate(((-58, 22, True, 'from upstream (target side): upstream block faces'),
                                                 (122, 22, False, 'from downstream: downstream block faces'))):
        for col, (tag, title, placed) in enumerate(layouts):
            ax = fig.add_subplot(2, len(layouts), row * len(layouts) + col + 1, projection='3d')

            def m(p):                                   # (X, Y, Z) -> plot (X, stretched beam, Y): beam horizontal
                return np.stack([p[..., 0], (p[..., 2] - zc) * DEPTH_X, p[..., 1]], -1)
            quads, cols = [], []
            for p in placed:
                lgz = p.V[:, :4, 2].mean(1) < p.V[:, 4:, 2].mean(1)      # LG face (vertices 0-3) is the upstream one
                sel = np.where((lgz == up)[:, None], np.arange(4), np.arange(4, 8))
                f = m(np.take_along_axis(p.V, sel[:, :, None], 1)[:, [0, 1, 3, 2]])
                quads += list(f)
                cols += [CMAP(t - 1) for t in p.pc.btype]
            ax.add_collection3d(Poly3DCollection(quads, facecolors=cols, edgecolors='none', alpha=0.95))
            segs = [m(np.array([v[a], v[b]])) for p in placed for v in p.B for a, b in ls.EDGES]
            scol = [half_edge(p) for p in placed for v in p.B for a, b in ls.EDGES]
            ax.add_collection3d(Line3DCollection(segs, colors=scol, linewidths=0.5))
            ssegs = [m(np.array([v[a], v[b]])) for v in (ls.star_solid(q['cx'], q['cy'], q['s0'], q['s1'])
                                                          for q in getattr(placed, 'star', ())) for a, b in ls.EDGES]
            if ssegs:
                ax.add_collection3d(Line3DCollection(ssegs, colors=STAR_COLOUR, linewidths=0.6))
            e = lim(placed)
            ax.set_xlim(-e, e)
            ax.set_zlim(-e, e)
            ax.set_ylim(-48 * DEPTH_X, 48 * DEPTH_X)
            ax.set_box_aspect((1, 96 * DEPTH_X / (2 * e), 1))
            zt = np.array([330, 350, 370, 390])
            ax.set_yticks((zt - zc) * DEPTH_X)
            ax.set_yticklabels([str(z) for z in zt])
            ax.view_init(elev=elev, azim=azim)
            ax.set_xlabel('X (cm)')
            ax.set_ylabel(f'z (cm), stretched x{DEPTH_X:g}')
            ax.set_zlabel('Y (cm)')
            ax.set_title(f'{title}\n{lab}', fontsize=11)
    fig.suptitle(f'3D views; wireframes: sector boxes, blue z > 0 / orange z < 0 sPHENIX half; beam direction stretched x{DEPTH_X:g}', fontsize=12)
    fig.tight_layout()
    fig.savefig(f'{OUT}/{name}.png', dpi=80)
    plt.close(fig)


def fig_back(layouts, name):
    """physical back view (from downstream, looking at the target; X mirrored), orthographic, boxes as outlines"""
    fig, ax = plt.subplots(1, len(layouts), figsize=(7.2 * len(layouts), 7.6))
    for a, (tag, title, placed) in zip(ax, layouts):
        polys, cols, boxes, bec = [], [], [], []
        for p in placed:
            for b in range(len(p.V)):
                polys.append(ls.hull2d(p.V[b][:, :2] * [-1, 1]))
                cols.append(CMAP(p.pc.btype[b] - 1))
            boxes += [ls.hull2d(v[:, :2] * [-1, 1]) for v in p.B]
            bec += [half_edge(p)] * len(p.B)
        a.add_collection(PolyCollection(polys, facecolors=cols, edgecolors='k', linewidths=0.12))
        a.add_collection(PolyCollection(boxes, facecolors='none', edgecolors=bec, linewidths=1.0))
        for r in star_rects(placed, project=False, mirror=True):
            a.add_patch(r)
        a.axhline(-300, color='k', lw=1.5)
        a.text(0, -297, 'hall floor', ha='center', fontsize=8)
        e = max(lim(placed), max(np.abs(p.ext_pts()[:, :2]).max() for p in placed) + 5)
        a.set_aspect('equal')
        a.set_xlim(e, -e)                               # seen from downstream: +X to the left
        a.set_ylim(min(-e, -310), e)                    # the hall floor (y = -300) in view
        a.set_xlabel('X (cm), seen from downstream (+X to the left)')
        a.set_ylabel('Y (cm)')
        a.set_title(title, fontsize=12)
    fig.suptitle('Back view, true size (orthographic, not projected). Outlines: sector boxes, blue z > 0 / orange z < 0 half; '
                 'green: STAR FECal modules; black: hall floor, 300 cm below the beam', fontsize=11)
    fig.tight_layout()
    fig.savefig(f'{OUT}/{name}.png', dpi=90)
    plt.close(fig)


def fig_sidetop(layouts, name):
    """side (YZ) and top (XZ) views of whole layouts, true size along X/Y, z stretched; boxes as outlines"""
    fig, ax = plt.subplots(2, len(layouts), figsize=(7.2 * len(layouts), 7.4))
    for col, (tag, title, placed) in enumerate(layouts):
        for row, (h, hl) in enumerate(((1, 'Y'), (0, 'X'))):
            a = ax[row, col]
            polys = [ls.hull2d(p.V[b][:, [h, 2]]) for p in placed for b in range(len(p.V))]
            cols = [CMAP(t - 1) for p in placed for t in p.pc.btype]
            a.add_collection(PolyCollection(polys, facecolors=cols, edgecolors='none', alpha=0.25))
            boxes = [ls.hull2d(v[:, [h, 2]]) for p in placed for v in p.B]
            bec = [half_edge(p) for p in placed for v in p.B]
            a.add_collection(PolyCollection(boxes, facecolors='none', edgecolors=bec, linewidths=0.4))
            for m in getattr(placed, 'star', ()):
                c = m['cy'] if h == 1 else m['cx']
                a.add_patch(plt.Rectangle((c - ls.STAR_FACE / 2, min(m['s0'], m['s1'])), ls.STAR_FACE, abs(m['s1'] - m['s0']),
                                          fc=STAR_COLOUR, ec='none', alpha=0.35))
                a.add_patch(plt.Rectangle((c - ls.STAR_FACE / 2, min(m['z0'], m['z1'])), ls.STAR_FACE, abs(m['z1'] - m['z0']),
                                          fc='none', ec=STAR_COLOUR, lw=0.4))
            for zz, txt in ((ls.ZF, 'old EC front'), (ls.ZEND_OLD, 'old EC back')):
                a.axhline(zz, color='b', lw=0.8, ls='--')
                a.text(-385, zz + 0.6, txt, fontsize=8, color='b')
            a.set_xlim(-410, 410)
            a.set_ylim(328, 440)
            a.set_xlabel(f'{hl} (cm)')
            a.set_ylabel('z (cm)')
            a.set_title(f'{title}: {"side view (YZ)" if h == 1 else "top view (XZ)"}', fontsize=10)
    fig.suptitle('Side and top views, all sectors overlaid (blocks faint, boxes as outlines; green: STAR FECal modules, '
                 'stack filled, readout space outlined); z axis stretched', fontsize=11)
    fig.tight_layout()
    fig.savefig(f'{OUT}/{name}.png', dpi=90)
    plt.close(fig)


def fig_front(placed, tag, title):
    fig, ax = plt.subplots(1, 2, figsize=(17, 7.6))
    draw_blocks(ax[0], placed)
    for p in placed:
        if p.pc.label:
            c = p.V.reshape(-1, 3).mean(0)
            s = ls.L / (c[2] - ls.ZT)
            vertical = np.ptp(p.proj(1)) > 1.5 * np.ptp(p.proj(0))     # runs turned 90 deg: label along the run
            ax[0].text(c[0] * s, c[1] * s, p.pc.label, ha='center', va='center', fontsize=6.5, color='w', weight='bold',
                       rotation=90 if vertical else 0)
    ax[0].set_title('blocks as seen from the target (projected to the front plane)')
    # the whole area the blocks cover (projected), not only the nominal annulus
    ex = math.ceil(max(p.proj(0).max() for p in placed)) + 5
    ey = math.ceil(max(np.abs(p.proj(1)).max() for p in placed)) + 5
    img = depth_image(placed, 0, ex, -ey, ey, 0.5)
    im = ax[1].imshow(img, origin='lower', extent=(0, ex, -ey, ey), cmap='viridis', vmin=0, vmax=24,
                      interpolation='nearest')
    fig.colorbar(im, ax=ax[1], label='absorber along the straight track from the target (X0)')
    ax[1].set_title('absorber depth from the target, right half (red: nominal annulus)')
    for a in ax:
        for r in (ls.RMIN, ls.RMAX):
            a.add_patch(plt.Circle((0, 0), r, fill=False, color='r', lw=1.0))
        a.set_aspect('equal')
        a.set_xlabel('X (cm)')
        a.set_ylabel('Y (cm)')
    e = lim(placed)
    ax[0].set_xlim(-e, e)
    ax[0].set_ylim(-e, e)
    ax[1].set_xlim(0, ex)
    ax[1].set_ylim(-ey, ey)
    fig.suptitle(title, fontsize=13)
    fig.tight_layout()
    fig.savefig(f'{OUT}/{tag}_front.png', dpi=100)
    plt.close(fig)


def fig_top(placed, tag, title, ybar=-141):
    """top view of one bar with the MRPC and the sPHENIX readout space drawn"""
    fig, ax = plt.subplots(figsize=(16, 5.2))
    ys = sorted({round(p.t[1], 1) for p in placed}, key=lambda y: abs(y - ybar))
    yb = ys[0]
    for p in placed:
        if abs(p.t[1] - yb) > 3:
            continue
        for b in range(1, len(p.V), 4):
            ax.fill(*ls.hull2d(p.V[b][:, [0, 2]]).T, color=CMAP(p.pc.btype[b] - 1), alpha=0.8, ec='k', lw=0.3)
            ax.fill(*ls.hull2d(p.F[b][:, [0, 2]]).T, color='0.55', ec='k', lw=0.3)
        for v in p.B:
            ax.fill(*ls.hull2d(v[:, [0, 2]]).T, fill=False, ec=half_edge(p), lw=1.3)
    xt = ls.RMAX + 35
    z0 = ls.ZF - 14
    if ls.SETUP == 'SIDIS':
        ax.axhspan(*MRPC_Z, color='orange', alpha=0.5)
        ax.text(-xt, MRPC_Z[1] + 0.3, 'FA MRPC (lite gcard)', fontsize=9, color='darkorange')
    if '_A_' in tag or '_readoutfront_' in tag:
        ax.axhspan(ls.ZF, ls.ZF + ls.READOUT, facecolor='none', hatch='///', edgecolor='0.4', lw=0)
        ax.text(xt, ls.ZF + 1.2, 'readout space (SiPM boards, cables)', fontsize=9, color='0.3', ha='right')
    ax.axhline(ls.ZF, color='b', lw=0.8)
    ax.text(-xt, ls.ZF + 0.4, f'old EC front z = {ls.ZF:.1f}', fontsize=9, color='b')
    ax.axhline(ls.ZEND_OLD, color='b', lw=0.8, ls='--')
    ax.text(-xt, ls.ZEND_OLD - 2.2, f'old EC back z = {ls.ZEND_OLD:.1f}', fontsize=9, color='b')
    for u in np.linspace(-ls.RMAX, ls.RMAX, 23):
        ax.plot([u * (z0 - ls.ZT) / ls.L, u * (ls.ZEND_OLD + 3 - ls.ZT) / ls.L], [z0, ls.ZEND_OLD + 3], 'r-', lw=0.35)
    ax.set_aspect('equal')
    ax.set_xlim(-ls.RMAX - 40, ls.RMAX + 40)
    zmax = max([ls.ZEND_OLD] + [p.ext_pts()[:, 2].max() for p in placed]) + 3
    ax.set_ylim(min(z0, min((p.B[..., 2].min() for p in placed if len(p.B)), default=z0) - 2), zmax)
    ax.set_xlabel('X (cm)')
    ax.set_ylabel('z (cm)')
    ax.set_title(f'{title}: top view of the bar at Y = {yb:.0f} cm (one phi column). Grey = light guides '
                 f'(+ SiPM side); red = straight tracks from the target')
    fig.tight_layout()
    fig.savefig(f'{OUT}/{tag}_top.png', dpi=100)
    plt.close(fig)


def fig_side(placed, tag, title):
    fig, ax = plt.subplots(figsize=(16, 5.6))
    for p in placed:
        for b in range(len(p.V)):
            cx = p.V[b].mean(0)[0]
            if not 25 < cx < 31:                     # blocks of one eta position near X = 28 cm
                continue
            ax.fill(*ls.hull2d(p.V[b][:, [1, 2]]).T, color=CMAP(p.pc.btype[b] - 1), alpha=0.8, ec='k', lw=0.3)
            ax.fill(*ls.hull2d(p.F[b][:, [1, 2]]).T, color='0.55', ec='k', lw=0.3)
        for v in p.B:
            if v[:, 0].min() < 28 < v[:, 0].max():
                ax.fill(*ls.hull2d(v[:, [1, 2]]).T, fill=False, ec=half_edge(p), lw=1.3)
    z0, z1 = ls.ZF - 9, max([ls.ZF + 41] + [p.ext_pts()[:, 2].max() + 3 for p in placed])
    for u in np.linspace(-ls.RMAX, ls.RMAX, 23):
        ax.plot([u * (z0 - ls.ZT) / ls.L, u * (z1 - ls.ZT) / ls.L], [z0, z1], 'r-', lw=0.35)
    ax.axhline(ls.ZF, color='b', lw=0.8)
    ax.set_aspect('equal')
    ax.set_xlim(-ls.RMAX - 25, ls.RMAX + 25)
    ax.set_ylim(z0, z1)
    ax.set_xlabel('Y (cm)')
    ax.set_ylabel('z (cm)')
    ax.set_title(f'{title}: side view (YZ) of the blocks at X = 25-31 cm (one eta position); '
                 'each bar is a wedge (4 phi blocks fanned)')
    fig.tight_layout()
    fig.savefig(f'{OUT}/{tag}_side.png', dpi=100)
    plt.close(fig)


def main_pvdis():
    ls.SETUP = 'PVDIS'
    ls.ZT, ls.ZF, ls.RMIN, ls.RMAX, ls.ZEND_OLD = ls.SETUPS['PVDIS']
    ls.L = ls.ZF - ls.ZT
    os.makedirs(OUT, exist_ok=True)
    rows = ls.load_blocks('module/sphenix_sector_pair_blocks.csv')
    fig_unit(rows)
    fig_sector_pair(rows)
    ls.BOX = 'real'                       # PVDIS layouts are built with --box real (decision 13)
    ls.GAP = 0.5
    # P1, P2, P3 shown the same way (user, 2026-12-20): per layout, readout back (default): front view + depth map,
    # top view of one bar, side view; side by side: patterns, back, side/top, 3D; readout front: patterns
    names = {'P1': 'P1: pinwheel, round hole', 'P2': 'P2: pinwheel, square hole', 'P3': 'P3: quarter-barrel arcs, square hole'}
    for lay in names:
        tag = f'{lay}_readoutback_pw_boxreal'
        placed = load_layout(rows, tag)
        title = f'PVDIS {names[lay]}, readout back'
        fig_front(placed, tag, title)
        fig_top(placed, tag, title, ybar=-54)
        fig_side(placed, tag, title)
        print('done', tag, flush=True)
    for ro in ('back', 'front'):
        items = [(f'{lay}_readout{ro}_pw_boxreal', f'{t} (readout {ro})') for lay, t in names.items()]
        fig_patterns(rows, items, name=f'patterns_P1_P2_P3_readout{ro}')
    layouts = [(tag, title, load_layout(rows, tag)) for tag, title in
               [(f'{lay}_readoutback_pw_boxreal', t) for lay, t in names.items()]]
    fig_back(layouts, 'back_P1_P2_P3_readoutback')
    fig_sidetop(layouts, 'sidetop_P1_P2_P3_readoutback')
    fig_views3d(layouts, 'views3d_P1_P2_P3_readoutback')


if __name__ == '__main__':
    main_pvdis()
