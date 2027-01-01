"""Geant4 VRML2FILE output (.wrl) -> binary glTF (.glb), for web and phone 3D viewers. Works for any GEMC geometry.

Copy of ../../../script/wrl2glb.py for this EC, kept the old way (user, 2026-12-22): the GEMC colours go into the .glb as they
are, without the sRGB -> linear conversion the general tool does since then, so all models here keep the same (paler) look.

    python3 -I wrl2glb.py <in.wrl> --list                      volumes in the file, largest first
    python3 -I wrl2glb.py <in.wrl> <out.glb> [--alpha REGEX=VALUE ...] [--skip REGEX ...]
    e.g. python3 -I wrl2glb.py g4_00.wrl pvdis.glb --alpha 'solenoid|cryo=0.2' --skip baffle_observer

Make the .wrl with ../../../script/vrml.vis (how to run is written there). Needs numpy.

REGEX is searched in the volume name with its copy number, as --list prints it (e.g. solid_sphenix_emcal_1sphSECa_m.7).
--alpha sets the opacity of the volumes that match (0 clear, 1 opaque; the first match counts), --skip leaves them out.
All others are opaque: Geant4's VRML driver writes one transparency for every shape (environment variable
G4VRML_TRANSPARENCY, default 0.7), so the file's value says nothing. Colours are the GEMC colours.
Every volume gives its own surface, so an outer volume hides what is inside until it is skipped or made translucent.
Units: Geant4 mm -> glTF m. Axes unchanged (Geant4 y is up, z the beam, as glTF's y-up).
"""
import argparse
import json
import re
import struct

import numpy as np

SHAPE = re.compile(r'diffuseColor\s+([\d.eE+-]+)\s+([\d.eE+-]+)\s+([\d.eE+-]+)'
                   r'.*?point\s*\[(.*?)\].*?coordIndex\s*\[(.*?)\]', re.S)


def shapes(src):
    """(volume name, (r, g, b), points (n, 3) in m, coordIndex text) of every shape in the file"""
    for chunk in open(src).read().split('#---------- SOLID:')[1:]:
        m = SHAPE.search(chunk)
        if m:
            yield (chunk.split('\n', 1)[0].strip(), (float(m[1]), float(m[2]), float(m[3])),
                   np.array(m[4].replace(',', ' ').split(), float).reshape(-1, 3) / 1000, m[5])


def list_volumes(src):
    vols = {}   # name without copy number -> [copies, colour, low corner, high corner]
    for name, rgb, pts, _ in shapes(src):
        v = vols.setdefault(re.sub(r'\.\d+$', '', name), [0, rgb, pts.min(0), pts.max(0)])
        v[0] += 1
        v[2], v[3] = np.minimum(v[2], pts.min(0)), np.maximum(v[3], pts.max(0))
    print('copies  colour  x, y, z extent of all copies together (m)  name')
    for name, (n, rgb, lo, hi) in sorted(vols.items(), key=lambda kv: -np.prod(kv[1][3] - kv[1][2])):
        print(f'{n:6d}  {"".join(f"{round(c * 255):02x}" for c in rgb)}  '
              + '  '.join(f'{a:7.3f}..{b:7.3f}' for a, b in zip(lo, hi)) + f'  {name}')


def convert(src, dst, alpha=(), skip=()):
    """alpha: (regex, opacity) pairs, the first match counts; skip: regexes"""
    groups = {}   # (r, g, b, a) -> list of (positions, normals)
    n, nskip, used = 0, 0, set()
    for name, rgb, pts, index in shapes(src):
        hit = next((s for s in skip if re.search(s, name)), None)
        if hit is not None:
            used.add(hit)
            nskip += 1
            continue
        rx, a = next(((r, a) for r, a in alpha if re.search(r, name)), (None, 1.0))
        used.add(rx)
        tris, face = [], []
        for i in map(int, index.replace(',', ' ').split()):       # fan-triangulate each face
            if i < 0:
                tris += [(face[0], face[k], face[k + 1]) for k in range(1, len(face) - 1)]
                face = []
            else:
                face.append(i)
        t = pts[np.array(tris)]                                   # (ntri, 3, 3)
        nrm = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
        nrm /= np.maximum(np.linalg.norm(nrm, axis=1, keepdims=True), 1e-12)
        groups.setdefault((*rgb, a), []).append((t.reshape(-1, 3), np.repeat(nrm, 3, axis=0)))
        n += 1
    for rx in [*skip, *(r for r, _ in alpha)]:
        if rx not in used:
            print(f'warning: {rx!r} changed no volume (names: --list)')
    if not n:
        raise SystemExit(f'{src}: no shapes to write')
    write_glb(groups, dst, 'wrl2glb.py (Geant4 VRML2FILE)')
    print(f'{dst}: {n} shapes, {nskip} skipped, {len(groups)} colours, '
          f'{sum(len(p) for g in groups.values() for p, _ in g) // 3} triangles')


def write_glb(groups, dst, generator):
    """groups: (r, g, b, a) -> list of (positions (N, 3) in m, normals (N, 3)), N a multiple of 3 (triangle list)."""
    blob, views, accs, meshes, mats, nodes = b'', [], [], [], [], []
    def add(arr, target, minmax=False):
        nonlocal blob
        data = arr.astype(np.float32).tobytes()
        views.append({'buffer': 0, 'byteOffset': len(blob), 'byteLength': len(data), 'target': target})
        blob += data + b'\0' * (-len(data) % 4)
        acc = {'bufferView': len(views) - 1, 'componentType': 5126, 'count': len(arr), 'type': 'VEC3'}
        if minmax:
            acc['min'], acc['max'] = arr.min(0).tolist(), arr.max(0).tolist()
        accs.append(acc)
        return len(accs) - 1
    for rgba, parts in groups.items():
        pos = np.concatenate([p for p, _ in parts])
        nor = np.concatenate([q for _, q in parts])
        mats.append({'pbrMetallicRoughness': {'baseColorFactor': list(rgba), 'metallicFactor': 0.1,
                                              'roughnessFactor': 0.8},
                     'doubleSided': True, **({'alphaMode': 'BLEND'} if rgba[3] < 1 else {})})
        meshes.append({'primitives': [{'attributes': {'POSITION': add(pos, 34962, True), 'NORMAL': add(nor, 34962)},
                                       'material': len(mats) - 1}]})
        nodes.append({'mesh': len(meshes) - 1})
    gltf = {'asset': {'version': '2.0', 'generator': generator}, 'scene': 0,
            'scenes': [{'nodes': list(range(len(nodes)))}], 'nodes': nodes, 'meshes': meshes, 'materials': mats,
            'accessors': accs, 'bufferViews': views, 'buffers': [{'byteLength': len(blob)}]}
    js = json.dumps(gltf).encode()
    js += b' ' * (-len(js) % 4)
    with open(dst, 'wb') as f:
        f.write(struct.pack('<III', 0x46546C67, 2, 12 + 8 + len(js) + 8 + len(blob)))
        f.write(struct.pack('<II', len(js), 0x4E4F534A) + js)
        f.write(struct.pack('<II', len(blob), 0x004E4942) + blob)


def alpha_arg(s):
    rx, a = s.rsplit('=', 1)
    if not 0 <= float(a) <= 1:
        raise ValueError
    return rx, float(a)


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='Geant4 VRML2FILE .wrl -> .glb')
    ap.add_argument('wrl')
    ap.add_argument('glb', nargs='?')
    ap.add_argument('--list', action='store_true', help='print the volumes in the file, largest first')
    ap.add_argument('--alpha', action='append', default=[], type=alpha_arg, metavar='REGEX=VALUE',
                    help='opacity 0-1 of the matching volumes (default 1)')
    ap.add_argument('--skip', action='append', default=[], metavar='REGEX', help='leave the matching volumes out')
    a = ap.parse_args()
    if a.list:
        list_volumes(a.wrl)
    elif a.glb:
        convert(a.wrl, a.glb, a.alpha, a.skip)
    else:
        ap.error('give <out.glb> or --list')
