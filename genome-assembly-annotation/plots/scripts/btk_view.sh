#!/usr/bin/env bash
# A plot of the BlobToolKit viewer as SVG and PNG, with large fonts and without the "Dataset:" label.
# usage: btk_view.sh <blobdir> <blob|cumulative|snail> <out prefix> <PNG width in pixels> [--param key=value ...]
# env: Apptainer; the container is downloaded unless BTK_IMG names a local image file
set -euo pipefail

blobdir=$(readlink -f "$1")
view=$2
prefix=$3
width=$4
shift 4
params=(--param largeFonts=true "$@")
image=${BTK_IMG:-docker://genomehubs/blobtoolkit:4.4.4}
outdir=$(readlink -f "$(dirname "$prefix")")
svg="$outdir/$(basename "$prefix").svg"
png="$outdir/$(basename "$prefix").png"

tmpdir=$(mktemp -d -p "$outdir" .btk_view.XXXX)
trap 'rm -rf "$tmpdir"' EXIT
mkdir "$tmpdir/home"
container=(singularity exec --containall --home "$tmpdir/home:/home/btk" -B "$blobdir" -B "$tmpdir" "$image")

# ---- SVG from the viewer; its browser can hang, so it is stopped after 5 min and started once more

run_viewer() {
    timeout --kill-after=10 300 "${container[@]}" blobtools view --driver firefox --view "$view" "${params[@]}" \
        --format svg --out "$tmpdir" --timeout 240 "$blobdir" > "$tmpdir/view.log" 2>&1
}
if ! run_viewer; then
    echo "blobtools view failed or timed out; retrying" >&2
    rm -f "$tmpdir"/*.svg
    run_viewer || { cat "$tmpdir/view.log"; exit 1; }
fi
viewer_svg=$(find "$tmpdir" -maxdepth 1 -name '*.svg' | sort | head -1)
[ -n "$viewer_svg" ] || { cat "$tmpdir/view.log"; exit 1; }

# ---- SVG without the label; prints the height in pixels at the given width

height=$(python3 - "$viewer_svg" "$svg" "$width" <<'EOF'
import re
import sys

source, out, width = sys.argv[1], sys.argv[2], float(sys.argv[3])
with open(source) as fh:
    svg = fh.read()
svg, n_labels = re.subn(r'<text[^>]*>\s*Dataset:[^<]*</text>', '', svg)
if n_labels > 1:
    sys.exit(f'more than one "Dataset:" label in {source} ({n_labels})')
with open(out, 'w') as fh:
    fh.write(svg)
_x, _y, view_width, view_height = map(float, re.search(r'viewBox="([-0-9. ]+)"', svg).group(1).split())
print(round(width * view_height / view_width))
EOF
)

# ---- PNG: screenshot of the SVG in Firefox, which draws the ring labels of the snail plot

cp "$svg" "$tmpdir/plot.svg"
cat > "$tmpdir/page.html" <<EOF
<html><body style='margin:0;background:#fff'>
<img src='plot.svg' style='width:${width}px;height:${height}px;display:block'>
</body></html>
EOF
"${container[@]}" firefox --headless --screenshot "$tmpdir/shot.png" --window-size="$width,$height" \
    "file://$tmpdir/page.html" > /dev/null 2>&1
mv "$tmpdir/shot.png" "$png"
