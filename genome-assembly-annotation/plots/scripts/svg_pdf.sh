#!/usr/bin/env bash
# Vector PDF of a square BlobToolKit SVG, printed by the Firefox of the BlobToolKit container.
# usage: svg_pdf.sh <in.svg> <out.pdf> <width in inches>
# env: Apptainer; the container is downloaded unless BTK_IMG names a local image file
set -euo pipefail

svg=$(readlink -f "$1")
pdf=$2
width=$3
image=${BTK_IMG:-docker://genomehubs/blobtoolkit:4.4.4}

tmpdir=$(mktemp -d -p "$(readlink -f "$(dirname "$pdf")")" .svg_pdf.XXXX)
trap 'rm -rf "$tmpdir"' EXIT
mkdir "$tmpdir/home"
cp "$svg" "$tmpdir/plot.svg"

cat > "$tmpdir/page.html" <<EOF
<html>
<head><style>
@page { margin: 0 }
body { margin: 0 }
img { display: block; width: ${width}in; height: ${width}in }
</style></head>
<body><img src='plot.svg'></body>
</html>
EOF

cat > "$tmpdir/print.py" <<'EOF'
import base64
import sys
import time

from selenium import webdriver
from selenium.webdriver.common.print_page_options import PrintOptions

folder = sys.argv[1]
width_cm = float(sys.argv[2]) * 2.54

page = PrintOptions()
page.page_width = width_cm
page.page_height = width_cm + 0.02   # without the slack a second, empty page is printed
page.margin_top = page.margin_bottom = page.margin_left = page.margin_right = 0
page.background = True
page.shrink_to_fit = False

options = webdriver.FirefoxOptions()
options.add_argument("-headless")
browser = webdriver.Firefox(options=options)
try:
    browser.get(f"file://{folder}/page.html")
    time.sleep(3)
    with open(f"{folder}/out.pdf", "wb") as out:
        out.write(base64.b64decode(browser.print_page(page)))
finally:
    browser.quit()
EOF

timeout --kill-after=10 180 singularity exec --containall --home "$tmpdir/home:/home/btk" -B "$tmpdir" "$image" \
    python3 "$tmpdir/print.py" "$tmpdir" "$width"
mv "$tmpdir/out.pdf" "$pdf"
