"""Import a Specctra session into a copy of a KiCad board and run KiCad's DRC.

usage: env -u DISPLAY <kicad AppImage> python3.11 ses_check.py board.kicad_pcb result.ses [--write]

The board and its project files (.kicad_pro, .kicad_dru, fp-lib-table) are copied to a
temporary directory; all tracks and vias are replaced by the session's routes, its polygon
wires (arcroute's fills, holes as windows) become zones of their net (solid pad connection,
each its own priority, the board's least track width as least thickness), the zones are
refilled, and the DRC run with the project's rules. Prints `violations N {...}` and
`unconnected N`. With --write the result is saved back into the board.
"""
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from collections import Counter

import pcbnew


def polygon_wires(text):
    """The session without its polygon wires, and those as (net, layer, outline, holes) with
    the points in KiCad's units (nm, y down)."""
    kept, fills, net = [], [], None
    for line in text.splitlines(keepends=True):
        m = re.match(r'\s*\(net (?:"([^"]*)"|(\S+))\s*$', line)
        if m:
            net = m.group(1) if m.group(1) is not None else m.group(2)
        if line.lstrip().startswith('(wire (polygon'):
            polys = re.findall(r'\(polygon (?:"[^"]*"|\S+) \S+((?: -?\d+)+)\)', line)
            layer = re.match(r'\s*\(wire \(polygon (?:"([^"]*)"|(\S+))', line)
            nums = [[int(x) for x in p.split()] for p in polys]
            pts = [[(n[i] * 100, -n[i + 1] * 100) for i in range(0, len(n), 2)] for n in nums]
            fills.append((net, layer.group(1) or layer.group(2), pts[0], pts[1:]))
        else:
            kept.append(line)
    return ''.join(kept), fills


def chain(pts):
    c = pcbnew.SHAPE_LINE_CHAIN()
    for x, y in pts:
        c.Append(x, y)
    c.SetClosed(True)
    return c


def add_zones(path, ses):
    """Add the session's fills to the board as zones of their net and refill all its zones."""
    board = pcbnew.LoadBoard(path)
    codes = {str(k): v.GetNetCode() for k, v in board.GetNetsByName().items()}
    for i, (net, layer, outline, holes) in enumerate(polygon_wires(open(ses).read())[1]):
        z = pcbnew.ZONE(board)
        z.SetLayer(board.GetLayerID(layer))
        z.SetNetCode(codes[net])
        # (into the zone's own outline: SetOutline keeps the pointer, which Python frees)
        poly = z.Outline()
        k = poly.AddOutline(chain(outline))
        for h in holes:
            poly.AddHole(chain(h), k)
        z.SetPadConnection(pcbnew.ZONE_CONNECTION_FULL)
        z.SetLocalClearance(0)
        z.SetMinThickness(board.GetDesignSettings().m_TrackMinWidth)
        z.SetIslandRemovalMode(pcbnew.ISLAND_REMOVAL_MODE_ALWAYS)
        z.SetAssignedPriority(i + 1)
        # the board owns it now
        z.thisown = False
        board.Add(z)
    pcbnew.ZONE_FILLER(board).Fill(board.Zones())
    pcbnew.SaveBoard(path, board)


if sys.argv[1] == '--zones':
    add_zones(sys.argv[2], sys.argv[3])
    sys.exit(0)

src, ses = sys.argv[1], sys.argv[2]
write = '--write' in sys.argv[3:]
work = tempfile.mkdtemp(prefix='ses_check_')
base = os.path.splitext(src)[0]
for ext in ('.kicad_pcb', '.kicad_pro', '.kicad_dru'):
    if os.path.exists(base + ext):
        shutil.copy(base + ext, work)
# the project's footprint libraries, still found from the copy
table = os.path.join(os.path.dirname(os.path.abspath(src)), 'fp-lib-table')
if os.path.exists(table):
    with open(os.path.join(work, 'fp-lib-table'), 'w') as f:
        f.write(open(table).read().replace('${KIPRJMOD}', os.path.dirname(os.path.abspath(src))))
dst = os.path.join(work, os.path.basename(src))

board = pcbnew.LoadBoard(dst)
for t in list(board.GetTracks()):
    board.Remove(t)
routes, fills = polygon_wires(open(ses).read())
plain = os.path.join(work, 'routes.ses')
open(plain, 'w').write(routes)
if not pcbnew.ImportSpecctraSES(board, plain):
    sys.exit('import failed')
pcbnew.ZONE_FILLER(board).Fill(board.Zones())
pcbnew.SaveBoard(dst, board)
if fills:
    # in a fresh interpreter: once tracks are removed, KiCad's Python no longer wraps what the
    # board returns (nor works reliably at all)
    subprocess.run([sys.executable, os.path.abspath(__file__), '--zones', dst, ses], check=True)
    print('fills', len(fills))
txt = open(dst).read()
print('tracks', txt.count('\n\t(segment'), 'arcs', txt.count('\n\t(arc'), 'vias', txt.count('\n\t(via'))

out = os.path.join(work, 'drc.json')
cli = os.path.join(os.path.dirname(sys.executable), 'kicad-cli')
if not os.path.exists(cli):
    cli = shutil.which('kicad-cli') or os.path.expanduser('~/.local/bin/kicad-cli')
r = subprocess.run([cli, 'pcb', 'drc', '--severity-all', '--format', 'json', '-o', out, dst], capture_output=True, text=True)
if r.returncode != 0:
    sys.exit('kicad-cli failed: %s' % r.stderr[-2000:])
d = json.load(open(out))
v = d.get('violations', [])
print('violations', len(v), dict(Counter(x['type'] for x in v)))
print('unconnected', len(d.get('unconnected_items', [])))
for x in d.get('unconnected_items', [])[:10]:
    print('  unconnected: %s' % '; '.join('%s @ (%.3f, %.3f)' % (i.get('description', '')[:60], i['pos']['x'], i['pos']['y']) for i in x.get('items', [])))
seen = Counter()
for x in v:
    if seen[x['type']] < 3:
        seen[x['type']] += 1
        pos = (x.get('items') or [{}])[0].get('pos', {})
        items = '; '.join(i.get('description', '')[:50] for i in x.get('items', []))
        print('  %s @ (%.3f, %.3f) [%s]' % (x['description'][:70], pos.get('x', 0), pos.get('y', 0), items))
if write:
    shutil.copy(dst, src)
    print('wrote', src)
shutil.rmtree(work)
