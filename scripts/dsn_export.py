"""Export a KiCad board as a Specctra DSN for arcroute.

usage: env -u DISPLAY <kicad AppImage> python3.11 dsn_export.py board.kicad_pcb out.dsn
           [--power LAYER ...] [--protect NET ...] [--typed TYPE=UM ...]

- the NPTH holes become keepout circles of their drill diameter at their places on every copper
  layer (KiCad exports them as circles of the pad size)
- --power LAYER: the layer is a plane layer (type power), used only through its plane polygons
- --protect NET: the net's existing wires and vias are kept (type protect)
- --typed TYPE=UM: custom design rules the DSN export does not carry, as Specctra typed
  clearances (e.g. wire_wire=127), added to the design rule and to every class rule
"""
import re
import sys

import pcbnew

src, dst = sys.argv[1], sys.argv[2]
opts = {'--power': [], '--protect': [], '--typed': []}
mode = None
for a in sys.argv[3:]:
    if a in opts:
        mode = opts[a]
    elif mode is None:
        sys.exit('unexpected argument %s' % a)
    else:
        mode.append(a)

board = pcbnew.LoadBoard(src)
if not pcbnew.ExportSpecctraDSN(board, dst):
    sys.exit('export failed')
t = open(dst).read()

# NPTH holes: drill circles at their board positions (DSN units are um, y up)
layers = re.findall(r'\(layer (\S+)\s*\n\s*\(type', t)
t = re.sub(r'\n\s*\(keepout "" \(circle \S+ \d+ -?\d+ -?\d+\)\)', '', t)
holes = ''
for fp in board.GetFootprints():
    for pad in fp.Pads():
        if pad.GetAttribute() == pcbnew.PAD_ATTRIB_NPTH:
            p, d = pad.GetPosition(), pad.GetDrillSize().x
            for lay in layers:
                holes += '\n    (keepout "" (circle %s %d %d %d))' % (lay, round(d / 1000), round(p.x / 1000), -round(p.y / 1000))
t = t.replace('\n    (via ', holes + '\n    (via ', 1)

if opts['--typed']:
    extra = ''.join('\n        (clearance %s (type %s))' % (v, k) for k, v in (item.split('=') for item in opts['--typed']))
    t = re.sub(r'(\(rule\s*\n(?:\s*\((?:width|clearance)[^\n]*\)\s*\n)*?\s*\(clearance [\d.]+\))', lambda m: m.group(1) + extra, t)
for layer in opts['--power']:
    t = re.sub(r'(\(layer %s\s*\n\s*\(type )signal(\))' % re.escape(layer), r'\1power\2', t)
for net in opts['--protect']:
    t = re.sub(r'(\((?:wire|via) [^\n]*\(net "?%s"?\)\(type )route(\))' % re.escape(net), r'\1protect\2', t)
open(dst, 'w').write(t)
print('wrote', dst)
