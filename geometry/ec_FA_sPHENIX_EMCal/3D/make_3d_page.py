"""Build 3D/layout_pvdis_3d.html: one self-contained page with the interactive 3D view of the PVDIS layouts.

    python3 -I 3D/make_3d_page.py        (geometry folder; needs 3D/P{1,2,3}back_layout.glb and model-viewer)

The models (.glb) and the viewer (model-viewer-4.0.0.min.js, Google model-viewer, BSD-3) are put inside the page, so it
needs no other file and works the same opened as a local file, from a web server, or sent to a phone. To keep it small
(0.6 MB instead of 22.5 MB) the blocks of a repeated sector are stored once and placed 64 times (shrink), and models and
viewer are gzip + base64, unpacked by the browser (DecompressionStream: browsers from about 2023 on).
The page text is below (PAGE); edit it here, not in the built html. The .glb files stay the source.
"""
import base64
import gzip
import json
import os
import struct

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
MODELS = [('P1 back', 'P1back_layout.glb'), ('P2 back', 'P2back_layout.glb'), ('P3 back', 'P3back_layout.glb')]
VIEWER = 'model-viewer-4.0.0.min.js'
OUT = 'layout_pvdis_3d.html'
SECTOR = 96 * 36                                     # vertices of one sector: 96 blocks of 12 triangles

PAGE = '''<!doctype html><html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>PVDIS EC layouts in 3D (sPHENIX EMCal)</title><style>
:root { --ink: #1a1d21; --muted: #5b6470; --line: #d8dde3; --tint: #f4f6f8; --accent: #2a5d8f; }
*, *::before, *::after { box-sizing: border-box; }
body { margin: 0; color: var(--ink); background: #fff; font: 15px/1.55 -apple-system, "Segoe UI", Roboto, "Helvetica Neue", Arial, sans-serif; }
main { max-width: 960px; margin: 0 auto; padding: 48px 28px 96px; }
header { border-bottom: 1px solid var(--line); padding-bottom: 20px; margin-bottom: 28px; }
.eyebrow { font-size: 12px; letter-spacing: 0.08em; text-transform: uppercase; color: var(--muted); margin-bottom: 6px; }
h1 { font-size: 28px; line-height: 1.2; margin: 0 0 6px; font-weight: 600; }
.sub { color: var(--muted); font-size: 14px; }
p { margin: 0 0 12px; }
a { color: var(--accent); text-decoration: none; }
code { font-family: ui-monospace, SFMono-Regular, Menlo, Consolas, monospace; font-size: 0.92em; background: var(--tint); padding: 1px 5px; border-radius: 3px; }
figure { margin: 16px 0; border: 1px solid var(--line); border-radius: 6px; overflow: hidden; }
model-viewer { width: 100%; height: 520px; background: #f3f4f6; }
.m3db button { margin: 0 6px 6px 0; padding: 4px 12px; border: 1px solid var(--line); background: #fff; cursor: pointer; }
.m3db button.on { background: var(--tint); font-weight: bold; }
</style></head><body><main>
<header><div class="eyebrow">SoLID EC layout study</div><h1>PVDIS EC layouts in 3D</h1>
<div class="sub">Interactive view of the layouts in <a href="../layout_pvdis.md">layout_pvdis.md</a>: sPHENIX EMCal sectors as the PVDIS forward-angle EC.</div></header>
<p>True scale, readout back (the default). Buttons switch layout: P1 (round hole), P2 (square hole), P3 (two quarter-barrel arcs per arm). What each layout is and how it was built: <a href="../layout_pvdis.md">layout_pvdis.md</a>, sections 1 and 5–7.</p>
<figure><div class="m3db">@BUTTONS@</div>
<model-viewer id="mv0" camera-controls touch-action="pan-y" camera-orbit="180deg 90deg auto" shadow-intensity="0" exposure="1.1" interaction-prompt="none"></model-viewer></figure>
<ul>
<li>It opens seen from the target side along the beam. Drag to rotate, pinch or scroll to zoom, two fingers to pan. The translucent sector boxes are coloured by sPHENIX half: blue z &gt; 0, orange z &lt; 0 (the mirror image); the blocks are grey; the same colours as the GEMC geometry. Green: the 48 STAR FECal modules in the hole corners of P2 and P3 (their stacks; the readout space behind is left out). Light guides and fibers are left out.</li>
<li>All three come from the layout tables, made the same way by <code>layout2glb.py</code>: the blocks and boxes of the layout study, as updated on 2026-12-21 (64 sectors each; STAR modules in P2 and P3). The GEMC geometry (P1back, P2back, P3back, and the STAR modules as the separate detector solid_sphenix_emcal_star) was rebuilt from these tables on 2026-12-22 (an earlier P2back made this way matched its GEMC export to 0.1 cm).</li>
<li>This page holds the models and the viewer (Google model-viewer, BSD-3) inside it, so it needs no other file: it works the same opened as a local file or from a web server. It is built by <code>make_3d_page.py</code> from the <code>.glb</code> files (<code>../readme.md</code>). It needs a browser from about 2023 or later.</li>
</ul>
</main>
<script>
const PACKED = {@MODELS@};
const VIEWER = "@VIEWER@";
const M3D = {};
const unpack = s => new Response(new Blob([Uint8Array.from(atob(s), c => c.charCodeAt(0))]).stream()
  .pipeThrough(new DecompressionStream('gzip')));
function m3d(btn) {
  for (const b of btn.parentNode.children) b.className = b === btn ? 'on' : '';
  document.getElementById('mv0').setAttribute('src', M3D[btn.textContent]);
}
(async () => {
  for (const k in PACKED) M3D[k] = URL.createObjectURL(new Blob([await unpack(PACKED[k]).arrayBuffer()], {type: 'model/gltf-binary'}));
  m3d(document.querySelector('.m3db button'));
  const s = document.createElement('script');
  s.type = 'module';
  s.textContent = await unpack(VIEWER).text();
  document.head.append(s);
})();
</script></body></html>
'''


def shrink(path):
    """.glb of layout2glb.py (first mesh: the blocks, sector after sector) -> smaller .glb with the same picture: every
    distinct sector (two: one per sPHENIX half) is one mesh, placed by a node matrix; equal vertices are shared."""
    data = open(path, 'rb').read()
    n = struct.unpack('<I', data[12:16])[0]
    old, body = json.loads(data[20:20 + n]), data[28 + n:]
    blob, views, accs, meshes, nodes = b'', [], [], [], []

    def read(i):
        acc = old['accessors'][i]
        return np.frombuffer(body, np.float32, acc['count'] * 3, old['bufferViews'][acc['bufferView']]['byteOffset']).reshape(-1, 3)

    def add(arr, target, ctype, kind, **minmax):
        nonlocal blob
        raw = arr.tobytes()
        views.append({'buffer': 0, 'byteOffset': len(blob), 'byteLength': len(raw), 'target': target})
        blob += raw + b'\0' * (-len(raw) % 4)
        accs.append({'bufferView': len(views) - 1, 'componentType': ctype, 'count': len(arr), 'type': kind, **minmax})
        return len(accs) - 1

    def mesh(pos, nor, material):
        v, index = np.unique(np.hstack([pos, nor]), axis=0, return_inverse=True)
        assert len(v) < 65536                                    # 16-bit indices
        p = v[:, :3]
        meshes.append({'primitives': [{
            'attributes': {'POSITION': add(p, 34962, 5126, 'VEC3', min=p.min(0).tolist(), max=p.max(0).tolist()),
                           'NORMAL': add(v[:, 3:], 34962, 5126, 'VEC3')},
            'indices': add(index.ravel().astype(np.uint16), 34963, 5123, 'SCALAR'), 'material': material}]})
        return len(meshes) - 1

    parts = [m['primitives'][0] for m in old['meshes']]
    pos, nor = (read(parts[0]['attributes'][k]) for k in ('POSITION', 'NORMAL'))
    kinds = []                                                   # (mesh, sector positions with a column of ones)
    for i in range(0, len(pos), SECTOR):
        p = pos[i:i + SECTOR].astype(float)
        for m, q in kinds:
            t = np.linalg.lstsq(q, p, rcond=None)[0]             # p = q t: rotation (3 rows) and shift (last row)
            if abs(q @ t - p).max() < 1e-5 and abs(t[:3] @ t[:3].T - np.eye(3)).max() < 1e-4:   # 0.01 mm
                nodes.append({'mesh': m, 'matrix': np.hstack([t, [[0], [0], [0], [1]]]).round(9).ravel().tolist()})
                break
        else:
            m = mesh(pos[i:i + SECTOR], nor[i:i + SECTOR], parts[0]['material'])
            kinds.append((m, np.hstack([p, np.ones((len(p), 1))])))
            nodes.append({'mesh': m})
    for part in parts[1:]:                                       # sector boxes, STAR modules: as they are
        nodes.append({'mesh': mesh(*(read(part['attributes'][k]) for k in ('POSITION', 'NORMAL')), part['material'])})
    js = json.dumps({'asset': old['asset'], 'scene': 0, 'scenes': [{'nodes': list(range(len(nodes)))}], 'nodes': nodes,
                     'meshes': meshes, 'materials': old['materials'], 'accessors': accs, 'bufferViews': views,
                     'buffers': [{'byteLength': len(blob)}]}, separators=(',', ':')).encode()
    js += b' ' * (-len(js) % 4)
    print(f'{os.path.basename(path)}: {len(pos) // SECTOR} sectors, {len(kinds)} different')
    return (struct.pack('<III', 0x46546C67, 2, 28 + len(js) + len(blob)) + struct.pack('<II', len(js), 0x4E4F534A) + js
            + struct.pack('<II', len(blob), 0x004E4942) + blob)


def pack(data):
    return base64.b64encode(gzip.compress(data, 9, mtime=0)).decode()


def main():
    buttons = ''.join(f'<button type="button" onclick="m3d(this)">{lab}</button>' for lab, _ in MODELS)
    models = ',\n'.join(f'"{lab}": "{pack(shrink(os.path.join(HERE, f)))}"' for lab, f in MODELS)
    viewer = pack(open(os.path.join(HERE, VIEWER), 'rb').read())
    page = PAGE.replace('@BUTTONS@', buttons).replace('@MODELS@', models).replace('@VIEWER@', viewer)
    open(os.path.join(HERE, OUT), 'w').write(page)
    print(os.path.join(HERE, OUT), f'{os.path.getsize(os.path.join(HERE, OUT)) / 1e6:.1f} MB')


if __name__ == '__main__':
    main()
