#!/usr/bin/env python3
"""Cut a window out of a Specctra DSN, for a small board that reproduces a problem.

usage: dsn_crop.py in.dsn out.dsn x0 y0 x1 y1   (mm, y as arcroute prints it: down positive)

The window becomes the boundary and the planes' outline. Kept: the components whose pins
all lie inside it (at least 1 mm), the keepouts inside it, and of every net the pins of kept components
(a net with no pin left goes; one with a single pin stays only if it is a plane's net, which
the pin fans out to). Existing wiring is dropped.
"""
import math
import re
import sys

TOKEN = re.compile(r'\s*(\(|\)|"[^"\n]*"|[^\s()"]+)')


def parse(text):
    stack = [[]]
    for tok in TOKEN.findall(text):
        if tok == '(':
            stack.append([])
        elif tok == ')':
            done = stack.pop()
            stack[-1].append(done)
        else:
            stack[-1].append(tok)
    return stack[0][0]


def dump(e, depth=0):
    if not isinstance(e, list):
        return e
    if e == ['string_quote']:
        return '(string_quote ")'
    if all(not isinstance(x, list) for x in e):
        return '(' + ' '.join(e) + ')'
    pad = '  ' * (depth + 1)
    head = [x for x in e if not isinstance(x, list)]
    out = '(' + ' '.join(head)
    for x in e:
        if isinstance(x, list):
            out += '\n' + pad + dump(x, depth + 1)
    return out + '\n' + '  ' * depth + ')'


def find(e, name):
    return [x for x in e if isinstance(x, list) and x and x[0] == name]


def main():
    src, dst = sys.argv[1], sys.argv[2]
    x0, y0, x1, y1 = (float(v) * 1000 for v in sys.argv[3:7])  # um
    inside = lambda x, y: x0 <= x <= x1 and y0 <= -y <= y1
    pcb = parse(open(src).read())
    structure = find(pcb, 'structure')[0]
    rect = [str(v) for v in (x0, -y0, x1, -y0, x1, -y1, x0, -y1, x0, -y0)]
    for b in find(structure, 'boundary'):
        b[1:] = [['path', 'pcb', '0'] + rect]
    planes = set()
    for p in find(structure, 'plane'):
        planes.add(p[1].strip('"'))
        layer = p[2][1]
        p[2] = ['polygon', layer, '0'] + rect
    structure[:] = [x for x in structure if not (isinstance(x, list) and x and x[0] == 'keepout' and isinstance(x[-1], list) and x[-1][0] == 'circle' and not inside(float(x[-1][3]), float(x[-1][4])))]
    # the pins of every image: (x, y), the last two numbers of a pin
    images = {}
    for img in find(find(pcb, 'library')[0], 'image'):
        images[img[1]] = [tuple(float(v) for v in [t for t in pin if not isinstance(t, list)][-2:]) for pin in find(img, 'pin')]
    margin = 1000

    def pins_inside(image, pl):
        x, y, side, rot = float(pl[2]), float(pl[3]), pl[4], math.radians(float(pl[5]))
        for px, py in images.get(image, []):
            if side == 'back':
                px = -px
            qx, qy = x + px * math.cos(rot) - py * math.sin(rot), y + px * math.sin(rot) + py * math.cos(rot)
            if not (x0 + margin <= qx <= x1 - margin and y0 + margin <= -qy <= y1 - margin):
                return False
        return True

    kept = set()
    for comp in find(find(pcb, 'placement')[0], 'component'):
        places = [x for x in comp[2:] if isinstance(x, list) and x[0] == 'place']
        keep = [pl for pl in places if pins_inside(comp[1], pl)]
        kept.update(pl[1].strip('"') for pl in keep)
        comp[:] = comp[:2] + keep
    placement = find(pcb, 'placement')[0]
    placement[:] = [x for x in placement if not (isinstance(x, list) and x[0] == 'component' and len(x) == 2)]
    network = find(pcb, 'network')[0]
    nets = set()
    for net in find(network, 'net'):
        name = net[1].strip('"')
        for pins in find(net, 'pins'):
            pins[1:] = [p for p in pins[1:] if p.strip('"').rsplit('-', 1)[0] in kept]
            n = len(pins) - 1
        if n >= 2 or (n == 1 and name in planes):
            nets.add(name)
    network[:] = [x for x in network if not (isinstance(x, list) and x[0] == 'net' and x[1].strip('"') not in nets)]
    for cls in find(network, 'class'):
        cls[:] = cls[:2] + [x for x in cls[2:] if isinstance(x, list) or x.strip('"') in nets]
    for w in find(pcb, 'wiring'):
        w[1:] = []
    open(dst, 'w').write(dump(pcb) + '\n')
    print(f'{len(kept)} components, {len(nets)} nets')


main()
