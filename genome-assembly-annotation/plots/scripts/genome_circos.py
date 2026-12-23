#!/usr/bin/env python3
"""Circular overview of the assembly.

Sectors: the chromosome-scale scaffolds; with --unplaced all other scaffolds joined in one sector "U".
Tracks, outside to inside, in windows: position, protein-coding genes, tRNA/ncRNA/rRNA, repeat coverage (each base
counted once), GC content (windows with more than 10% ACGT). With --links the gene pairs of a table in the centre.

Without arguments: the release, with unplaced scaffolds and gene pairs, in windows of 0.5 Mb.
Outputs: <out prefix>.png, .pdf, and .tsv with the values per window
env: porites-sp-indo-ms
"""
import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig_style  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
import numpy as np  # noqa: E402
from pycirclize import Circos  # noqa: E402

UNPLACED = 'U'
RNA_TYPES = ('tRNA', 'ncRNA', 'rRNA')
LINK_LABELS = {'unplaced': 'Gene copies, unplaced scaffold and chromosome',
               'between': 'Gene copies, two chromosomes',
               'within': 'Gene copies, same chromosome'}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('style', help='style.json of style_json.R')
parser.add_argument('fasta', help='scaffolds')
parser.add_argument('gff', help='gene annotation')
parser.add_argument('repeat_gff', help='repeats')
parser.add_argument('n_chrom', type=int, help='number of chromosome-scale scaffolds: scaffold_1 to scaffold_<n>')
parser.add_argument('prefix', help='out prefix')
parser.add_argument('--window', type=int, default=1_000_000, help='bp')
parser.add_argument('--unplaced', action='store_true')
parser.add_argument('--links', help='possible_haplotigs.tsv of the release: pairs of near-identical genes')
arguments = sys.argv[1:]
if not arguments:
    style_file, release = fig_style.standard_files('plots/genome_circos')
    name = 'Porites_sp._Indonesia_ID_GA_Por_15'
    arguments = [style_file, f'{release}/genome/{name}.scaffolds.fa', f'{release}/annotation/{name}.gff3',
                 f'{release}/repeats/repeats.gff3', '14', 'plots/genome_circos/genome_circos',
                 '--window', '500000', '--unplaced', '--links', f'{release}/annotation/extra/possible_haplotigs.tsv']
args = parser.parse_args(arguments)

colours = fig_style.load(args.style)['col']
window = args.window
chromosomes = [f'scaffold_{i}' for i in range(1, args.n_chrom + 1)]


# ---- sequences of the sectors

def read_fasta(path):
    name, parts = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(parts).upper()
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    yield name, ''.join(parts).upper()


sequences = {}      # sector -> sequence
sector_of = {}      # scaffold -> (sector, offset in the sector)
unplaced = []
unplaced_length = 0
for scaffold, seq in read_fasta(args.fasta):
    if scaffold in chromosomes:
        sequences[scaffold] = seq
        sector_of[scaffold] = (scaffold, 0)
    elif args.unplaced:
        sector_of[scaffold] = (UNPLACED, unplaced_length)
        unplaced.append(seq)
        unplaced_length += len(seq)
if args.unplaced:
    sequences[UNPLACED] = ''.join(unplaced)

sectors = chromosomes + ([UNPLACED] if args.unplaced else [])
sizes = {sector: len(sequences[sector]) for sector in sectors}
starts = {sector: np.arange(0, sizes[sector], window) for sector in sectors}   # window starts


def locate(scaffold, position):
    """Sector and coordinate of a position on a scaffold."""
    sector, offset = sector_of[scaffold]
    return sector, offset + position


def read_gff(path):
    """Features on the scaffolds that are drawn."""
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip('\n').split('\t')
            if not line.startswith('#') and len(fields) >= 9 and fields[0] in sector_of:
                yield fields[0], fields[2], int(fields[3]), int(fields[4]), fields[8]


# ---- GC content

def gc_content(seq):
    n_acgt = len(seq) - seq.count('N')
    return (seq.count('G') + seq.count('C')) / n_acgt if n_acgt > window / 10 else np.nan


gc = {sector: np.array([gc_content(sequences[sector][x:x + window]) for x in starts[sector]]) for sector in sectors}
gc_min = np.nanmin([np.nanmin(values) for values in gc.values()])
gc_max = np.nanmax([np.nanmax(values) for values in gc.values()])

# ---- genes and RNAs, at their midpoints

gene_position = {}
coding_genes = set()
rna_positions = {sector: [] for sector in sectors}
for scaffold, feature, start, end, attributes in read_gff(args.gff):
    sector, position = locate(scaffold, (start + end) // 2)
    if feature == 'gene':
        gene_position[re.search(r'ID=([^;]+)', attributes).group(1)] = (sector, position)
    elif feature == 'mRNA':
        coding_genes.add(re.search(r'Parent=([^;]+)', attributes).group(1))
    elif feature in RNA_TYPES:
        rna_positions[sector].append((position, feature))

n_genes = {sector: np.zeros(len(starts[sector])) for sector in sectors}
for gene in coding_genes & gene_position.keys():
    sector, position = gene_position[gene]
    n_genes[sector][min(position // window, len(n_genes[sector]) - 1)] += 1
max_genes = max(values.max() for values in n_genes.values())

# ---- repeat coverage; a base in both classes counts as classified

is_classified = {sector: np.zeros(sizes[sector] + 1, dtype=np.int8) for sector in sectors}
is_unclassified = {sector: np.zeros(sizes[sector] + 1, dtype=np.int8) for sector in sectors}
for scaffold, _feature, start, end, attributes in read_gff(args.repeat_gff):
    sector, position = locate(scaffold, start - 1)
    mask = is_unclassified if 'Class=Unknown' in attributes else is_classified
    mask[sector][position:position + end - start + 1] = 1


def window_means(values, sector):
    return np.array([values[x:x + window].mean() for x in starts[sector]])


classified = {sector: window_means(is_classified[sector], sector) for sector in sectors}
unclassified = {sector: window_means(is_unclassified[sector] & (1 - is_classified[sector]), sector)
                for sector in sectors}

# ---- gene pairs

links = []   # ((sector, position), (sector, position))
if args.links:
    with open(args.links) as fh:
        for line in fh:
            pair = line.rstrip('\n').split('\t')[:2]
            if len(pair) == 2 and all(gene in gene_position for gene in pair):
                links.append(tuple(gene_position[gene] for gene in pair))


def link_kind(sector1, sector2):
    if UNPLACED in (sector1, sector2):
        return 'unplaced'
    return 'within' if sector1 == sector2 else 'between'


# ---- tracks

gene_ramp = LinearSegmentedColormap.from_list('genes', colours['seq_ramp'])
circos = Circos(sizes, space=2.0, start=0, end=360)
for circos_sector in circos.sectors:
    sector = circos_sector.name
    is_unplaced = sector == UNPLACED
    centres = np.minimum(starts[sector] + window / 2, (starts[sector] + sizes[sector]) / 2)
    circos_sector.text(sector.replace('scaffold_', ''), r=108, size=9, weight='bold', color=colours['ink'])

    track = circos_sector.add_track((97, 100))
    track.axis(fc=colours['other'] if is_unplaced else colours['ink_muted'], ec='none')
    track.xticks_by_interval(20_000_000 if is_unplaced else 10_000_000, label_size=6, label_orientation='vertical',
                             label_formatter=lambda v: f'{v / 1e6:.0f}', text_kws={'color': colours['ink_muted']},
                             line_kws={'color': colours['ink_muted']})

    track = circos_sector.add_track((88, 95))
    track.axis(ec='none')
    track.heatmap(n_genes[sector].reshape(1, -1), vmin=0, vmax=max_genes, cmap=gene_ramp, rect_kws={'ec': 'none'})

    track = circos_sector.add_track((84, 87))
    track.axis(ec='none')
    for position, rna_type in rna_positions[sector]:
        track.line([position, position], [0, 1], vmin=0, vmax=1, lw=0.3, color=colours['genome_rna'][rna_type])

    track = circos_sector.add_track((64, 82))
    track.axis(fc=colours['band'], ec='none')
    track.fill_between(centres, classified[sector] + unclassified[sector], vmin=0, vmax=1,
                       color=colours['repeat']['unclassified'], lw=0)
    track.fill_between(centres, classified[sector], vmin=0, vmax=1, color=colours['repeat']['classified'], lw=0)

    track = circos_sector.add_track((48, 62))
    track.axis(fc=colours['band'], ec='none')
    has_gc = ~np.isnan(gc[sector])
    track.line(centres[has_gc], gc[sector][has_gc], vmin=gc_min, vmax=gc_max, color=colours['gc'], lw=0.6)

n_links = {kind: 0 for kind in LINK_LABELS}
for (sector1, position1), (sector2, position2) in links:
    kind = link_kind(sector1, sector2)
    n_links[kind] += 1
    circos.link((sector1, position1, position1 + 1), (sector2, position2, position2 + 1), r1=46, r2=46,
                color=colours['link'][kind], alpha=0.18 if kind == 'unplaced' else 0.45, lw=0.35)

# ---- figure with the legend and the colour bar of the genes below

fig = circos.plotfig(figsize=(7, 7))
handles = [Line2D([], [], color=colours['genome_rna'][rna_type], lw=1.2, label=rna_type) for rna_type in RNA_TYPES]
handles += [Patch(color=colours['repeat']['classified'], label='Repeats, classified families'),
            Patch(color=colours['repeat']['unclassified'], label='Repeats, unclassified families'),
            Line2D([], [], color=colours['gc'], lw=1.5, label='GC content')]
handles += [Line2D([], [], color=colours['link'][kind], lw=1.5, label=label)
            for kind, label in LINK_LABELS.items() if n_links[kind]]
legend = fig.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, 0.0), ncol=3, fontsize=7.5,
                    frameon=False, handlelength=1.6, columnspacing=1.8, labelspacing=0.45)

fig.canvas.draw()
box = legend.get_window_extent().transformed(fig.transFigure.inverted())
bar_axes = fig.add_axes([box.x0 + 0.012, box.y0 - 0.055, 0.24, 0.014])
bar = fig.colorbar(ScalarMappable(norm=Normalize(0, max_genes), cmap=gene_ramp), cax=bar_axes,
                   orientation='horizontal')
bar.outline.set_visible(False)
bar.ax.tick_params(labelsize=7, length=2, colors=colours['ink_muted'])
bar.set_label(f'Protein-coding genes per {window / 1e6:g} Mb', size=7.5, color=colours['ink'], labelpad=3)
bar.ax.xaxis.set_label_position('top')
fig_style.save(fig, args.prefix, bbox_inches='tight', pad_inches=0.05)

# ---- table

with open(args.prefix + '.tsv', 'w') as out:
    out.write('sector\tstart\tprotein_coding_genes\trepeat_classified\trepeat_unclassified\tgc\n')
    for sector in sectors:
        columns = (starts[sector], n_genes[sector], classified[sector], unclassified[sector], gc[sector])
        for start, genes, known, unknown, gc_value in zip(*columns):
            out.write(f'{sector}\t{start}\t{int(genes)}\t{known:.4f}\t{unknown:.4f}\t{gc_value:.4f}\n')
print(f'{len(sectors)} sectors, {sum(sizes.values()):,} bp; unplaced scaffolds {len(unplaced):,}; '
      f'max genes/window {int(max_genes)}; GC {100 * gc_min:.1f}-{100 * gc_max:.1f}%; links {n_links}')
