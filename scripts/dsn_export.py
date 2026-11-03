"""Export a KiCad board as a Specctra DSN for arcroute.

usage: env -u DISPLAY <kicad AppImage> python3.11 dsn_export.py board.kicad_pcb out.dsn
           [--power LAYER ...] [--protect NET ...] [--typed TYPE=UM ...] [--connector UM]

- the NPTH holes become keepout circles of their drill diameter at their places on every copper
  layer (KiCad exports them as circles of the pad size)
- --power LAYER: the layer is a plane layer (type power), used only through its plane polygons
- --protect NET: the net's existing wires and vias are kept (type protect)
- --typed TYPE=UM: custom design rules the DSN export does not carry, as Specctra typed
  clearances (e.g. wire_wire=127), added to the design rule and to every class rule
- connector pads (KiCad pad type "Connector") are no SMD pads to KiCad's custom rules, so
  they and the wires beside them keep their net classes' clearances: their pins get padstacks
  with a rule of their own (the pad's class clearance), which no typed clearance names
- --connector UM: that rule's clearance instead, for rules that do name connector pads (e.g.
  a through-hole pad rule with the condition Pad_Type != 'SMD')
"""
import re
import sys

import pcbnew

src, dst = sys.argv[1], sys.argv[2]
opts = {'--power': [], '--protect': [], '--typed': [], '--connector': []}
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
# connector pads: (reference, pin) -> the clearance of the pad's class (um)
conn = {}
for fp in board.GetFootprints():
    for pad in fp.Pads():
        if pad.GetAttribute() == pcbnew.PAD_ATTRIB_CONN:
            own = int(opts['--connector'][0]) if opts['--connector'] else round(pad.GetOwnClearance(pad.GetLayer()) / 1000)
            conn[(fp.GetReference(), pad.GetNumber())] = own
# the image of every component reference
image_of = {}
for m in re.finditer(r'\(component ("[^"]*"|\S+)\s*\n((?:\s*\(place [^\n]*\n)+)', t):
    for ref in re.findall(r'\(place ("[^"]*"|\S+) ', m.group(2)):
        image_of[ref.strip('"')] = m.group(1)
# per image: pin -> clearance, the same for every component of the image
rules = {}
for (ref, pin), c in conn.items():
    pins = rules.setdefault(image_of[ref], {})
    if pins.setdefault(pin, c) != c:
        sys.exit('pin %s of image %s has different clearances' % (pin, image_of[ref]))
added = set()
for image, pins in rules.items():
    start = t.index('(image %s\n' % image)
    end = t.index('\n    (', start + 1)
    block = t[start:end]
    for pin, c in pins.items():
        m = re.search(r'\(pin (\S+) %s ' % re.escape(pin), block)
        name = '%s_clearance_%d' % (m.group(1), c)
        block = block[:m.start(1)] + name + block[m.end(1):]
        added.add((m.group(1), name, c))
    t = t[:start] + block + t[end:]
for old, name, c in sorted(added):
    m = re.search(r'\n    \(padstack %s\n(.*?)\n    \)' % re.escape(old), t, re.S)
    t = t.replace(m.group(0), m.group(0) + '\n    (padstack %s\n%s\n      (rule (clearance %d))\n    )' % (name, m.group(1), c), 1)
open(dst, 'w').write(t)
print('wrote', dst)
