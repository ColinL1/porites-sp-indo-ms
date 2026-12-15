#!/usr/bin/env bash
# svg_pdf.sh: a BlobToolKit SVG (btk_view.sh) as a vector PDF, printed by the container's Firefox (the one that
# makes the PNG), one page the size of the plot.
# usage: svg_pdf.sh in.svg out.pdf width_in        (square plot)
set -euo pipefail
SVG=$(readlink -f "$1"); OUT=$2; W_IN=$3
IMG=${BTK_IMG:-$HOME/SINGULARITY_CACHE/genomehubs-blobtoolkit-4.4.4.img}
WORK=$(mktemp -d -p "$(readlink -f "$(dirname "$OUT")")" .svg_pdf.XXXX); trap 'rm -rf "$WORK"' EXIT
mkdir "$WORK/home"; cp "$SVG" "$WORK/plot.svg"
cat > "$WORK/page.html" <<H
<html><head><style>@page{margin:0}body{margin:0}img{display:block;width:${W_IN}in;height:${W_IN}in}</style></head><body><img src='plot.svg'></body></html>
H
cat > "$WORK/print.py" <<'P'
import base64, sys, time
from selenium import webdriver
from selenium.webdriver.common.print_page_options import PrintOptions
work, w = sys.argv[1], float(sys.argv[2]) * 2.54
o = webdriver.FirefoxOptions(); o.add_argument("-headless")
d = webdriver.Firefox(options=o)
try:
    d.get(f"file://{work}/page.html"); time.sleep(3)
    p = PrintOptions()
    p.page_width = w; p.page_height = w + 0.02          # cm; slack against a second, empty page
    p.margin_top = p.margin_bottom = p.margin_left = p.margin_right = 0
    p.background = True; p.shrink_to_fit = False
    open(f"{work}/out.pdf", "wb").write(base64.b64decode(d.print_page(p)))
finally:
    d.quit()
P
timeout --kill-after=10 180 singularity exec --containall --home "$WORK/home:/home/btk" -B "$WORK" "$IMG" \
  python3 "$WORK/print.py" "$WORK" "$W_IN"
mv "$WORK/out.pdf" "$OUT"
