#!/usr/bin/env python3
"""Crop an arcroute SVG to a window (model mm, y as printed by arcroute = -model y) and render PNG.
usage: svgcrop.py in.svg out.png x0 y0 x1 y1 [px]"""
import re
import subprocess
import sys

src, out, x0, y0, x1, y1 = sys.argv[1:7]
px = int(sys.argv[7]) if len(sys.argv) > 7 else 1000
x0, y0, x1, y1 = map(float, (x0, y0, x1, y1))
w, h = x1 - x0, y1 - y0
text = open(src).read()
text = re.sub(r'viewBox="[^"]*" width="[^"]*" height="[^"]*"',
              f'viewBox="{x0} {y0} {w} {h}" width="{px}" height="{int(px * h / w)}"', text, count=1)
tmp = out + ".svg"
open(tmp, "w").write(text)
subprocess.run(["inkscape", "--export-type=png", f"--export-width={px}", tmp, "-o", out], check=True, capture_output=True)
print(out)
