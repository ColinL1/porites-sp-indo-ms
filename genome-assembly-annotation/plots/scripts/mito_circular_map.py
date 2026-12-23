#!/usr/bin/env python3
"""Circular map of the mitogenome.

Tracks, outside to inside: genes (CDS as arrows, the intron of a split gene as a line; rRNA and tRNA as blocks),
position, GC content as deviation from the mean, GC skew (G - C) / (G + C).

Without arguments: the mitogenome of the release.
Outputs: <out prefix>.png, .pdf, and .tsv with the features drawn
env: porites-sp-indo-ms
"""
import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fig_style  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402
from pycirclize import Circos  # noqa: E402

WINDOW = 100   # bp, GC content and skew
STEP = 20
SKEW_ALPHA = 0.5
AMINO_ACIDS = {'Ala': 'A', 'Arg': 'R', 'Asn': 'N', 'Asp': 'D', 'Cys': 'C', 'Gln': 'Q', 'Glu': 'E', 'Gly': 'G',
               'His': 'H', 'Ile': 'I', 'Leu': 'L', 'Lys': 'K', 'Met': 'M', 'Phe': 'F', 'Pro': 'P', 'Ser': 'S',
               'Thr': 'T', 'Trp': 'W', 'Tyr': 'Y', 'Val': 'V'}
GROUP_NAMES = {'COX': 'Cytochrome c oxidase', 'ND': 'NADH dehydrogenase', 'CYTB': 'Cytochrome b',
               'ATP': 'ATP synthase', 'rRNA': 'rRNA', 'tRNA': 'tRNA'}

parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('style', help='style.json of style_json.R')
parser.add_argument('fasta', help='mitogenome')
parser.add_argument('gff', help='annotation of the mitogenome')
parser.add_argument('prefix', help='out prefix')
arguments = sys.argv[1:]
if not arguments:
    style_file, release = fig_style.standard_files('plots/mitogenome')
    arguments = [style_file, f'{release}/mitogenome/mitogenome.fasta', f'{release}/mitogenome/mitogenome.liftoff.gff3',
                 'plots/mitogenome/mitogenome']
args = parser.parse_args(arguments)

colours = fig_style.load(args.style)['col']
group_colours = colours['mito']
gc_colour = colours['other']


# ---- sequence and features

def attribute(text, key):
    match = re.search(key + r'=([^;]+)', text)
    return match.group(1) if match else ''


def gene_group(gene):
    return next((group for group in ('COX', 'ND', 'ATP') if gene.startswith(group)), 'CYTB')


def rna_name(feature, product):
    if feature == 'tRNA':
        return 'trn' + AMINO_ACIDS.get(product.replace('tRNA-', ''), product)
    return 'rnl' if product.startswith('16S') else 'rns'


with open(args.fasta) as fh:
    seq = ''.join(line.strip() for line in fh if not line.startswith('>')).upper()
length = len(seq)

cds = {}    # gene -> [(start, end, strand)]
rnas = []   # (type, name, start, end, strand)
with open(args.gff) as fh:
    for line in fh:
        if line.startswith('#') or not line.strip():
            continue
        fields = line.rstrip('\n').split('\t')
        feature, attributes = fields[2], fields[8]
        position = (int(fields[3]), int(fields[4]), fields[6])
        if feature == 'CDS':
            cds.setdefault(attribute(attributes, 'gene'), []).append(position)
        elif feature in ('tRNA', 'rRNA'):
            rnas.append((feature, rna_name(feature, attribute(attributes, 'product')), *position))

# ---- genes

circos = Circos({'mito': length}, space=0, start=0, end=360)
sector = circos.sectors[0]
gene_track = sector.add_track((80, 92))
gene_track.axis(fc='none', ec='none')
gene_track.line([0, length], [0.5, 0.5], vmin=0, vmax=1, lw=0.6, color=colours['other'])

gene_label = {'min_r': 92, 'max_r': 100, 'label_size': 8, 'text_kws': {'weight': 'bold', 'color': colours['ink']},
              'line_kws': {'color': colours['ink_muted'], 'lw': 0.5}}
trna_label = {'min_r': 92, 'max_r': 97, 'label_size': 7, 'text_kws': {'color': colours['ink_muted']},
              'line_kws': {'color': colours['ink_muted'], 'lw': 0.4}}
drawn = []   # rows of the table

for gene, exons in cds.items():
    exons.sort()
    group = gene_group(gene)
    colour = group_colours[group]
    for start, end, strand in exons:
        gene_track.arrow(start - 1, end, head_length=2, shaft_ratio=0.75, fc=colour, ec='white', lw=0.4,
                         r_lim=(81, 91))
        drawn.append(('CDS', gene, group, start, end, strand))
    for exon, next_exon in zip(exons, exons[1:]):
        gene_track.line([exon[1], next_exon[0] - 1], [0.5, 0.5], vmin=0, vmax=1, lw=2.2, color=colour, alpha=0.45)
    for start, end, _strand in exons:
        gene_track.annotate((start + end) / 2, gene, **gene_label)

for feature, name, start, end, strand in rnas:
    is_trna = feature == 'tRNA'
    gene_track.rect(start - 1, end, r_lim=(82, 90) if is_trna else (81, 91), fc=group_colours[feature], ec='white',
                    lw=0.3)
    gene_track.annotate((start + end) / 2, name, **(trna_label if is_trna else gene_label))
    drawn.append((feature, name, feature, start, end, strand))

# ---- position

position_track = sector.add_track((78.5, 79))
position_track.axis(fc=colours['grid'], ec='none')
position_track.xticks_by_interval(2000, outer=False, label_formatter=lambda v: f'{v / 1000:.0f} kb', label_size=7,
                                  tick_length=1.2, text_kws={'color': colours['ink_muted']})

# ---- GC content and skew in windows

window_starts = range(0, length - WINDOW + 1, STEP)
window_centres = [start + WINDOW / 2 for start in window_starts]
gc_content, gc_skew = [], []
for start in window_starts:
    window = seq[start:start + WINDOW]
    n_g, n_c = window.count('G'), window.count('C')
    gc_content.append((n_g + n_c) / WINDOW)
    gc_skew.append((n_g - n_c) / (n_g + n_c) if n_g + n_c else 0)
mean_gc = sum(gc_content) / len(gc_content)
gc_deviation = [value - mean_gc for value in gc_content]


def add_gc_track(radius, values, **kwargs):
    track = sector.add_track(radius)
    track.axis(fc=colours['band'], ec='none')
    limit = max(abs(value) for value in values)
    track.fill_between(window_centres, values, vmin=-limit, vmax=limit, color=gc_colour, lw=0, **kwargs)


add_gc_track((58, 72), gc_deviation)
add_gc_track((43, 57), gc_skew, alpha=SKEW_ALPHA)

# ---- figure with the legend in the centre

fig = circos.plotfig(figsize=(6, 6))
handles = [Patch(color=group_colours[group], label=label) for group, label in GROUP_NAMES.items()]
handles += [Patch(color=gc_colour, label='GC content (deviation from mean)'),
            Patch(color=gc_colour, alpha=SKEW_ALPHA, label='GC skew')]
fig.legend(handles=handles, loc='center', bbox_to_anchor=(0.5, 0.5), fontsize=7.5, frameon=False,
           handlelength=1.2, handleheight=0.9, labelspacing=0.45)
fig_style.save(fig, args.prefix, bbox_inches='tight', pad_inches=0.05)

with open(args.prefix + '.tsv', 'w') as out:
    out.write('type\tname\tgroup\tstart\tend\tstrand\n')
    for row in drawn:
        out.write('\t'.join(map(str, row)) + '\n')

n_rrna = sum(rna[0] == 'rRNA' for rna in rnas)
print(f'{length:,} bp, GC {100 * (seq.count("G") + seq.count("C")) / length:.1f}%, {len(cds)} protein-coding genes, '
      f'{n_rrna} rRNA, {len(rnas) - n_rrna} tRNA')
