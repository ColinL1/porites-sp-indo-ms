#!/usr/bin/env bash
# Snail plot of the release assembly: plots/btk/snail.png, .svg and .pdf.
# usage: snail_plot.sh
# env: Apptainer; the container is downloaded unless BTK_IMG names a local image file
set -euo pipefail
cd "$(dirname "$0")/../.."

mkdir -p plots/btk
bash plots/scripts/btk_view.sh ../data/results_v1.2/03f_final_snail/final_blobdir snail plots/btk/snail 2400
bash plots/scripts/svg_pdf.sh plots/btk/snail.svg plots/btk/snail.pdf 6
