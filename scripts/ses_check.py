"""Import a Specctra session into a copy of a KiCad board and run KiCad's DRC.

usage: env -u DISPLAY <kicad AppImage> python3.11 ses_check.py board.kicad_pcb result.ses [--write]

The board and its project files (.kicad_pro, .kicad_dru, fp-lib-table) are copied to a
temporary directory; all tracks and vias are replaced by the session's routes, the zones
refilled, and the DRC run with the project's rules. Prints `violations N {...}` and `unconnected N`. With --write the
result is saved back into the board.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from collections import Counter

import pcbnew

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
if not pcbnew.ImportSpecctraSES(board, ses):
    sys.exit('import failed')
pcbnew.ZONE_FILLER(board).Fill(board.Zones())
pcbnew.SaveBoard(dst, board)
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
