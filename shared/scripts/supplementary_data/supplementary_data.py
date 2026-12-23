#!/usr/bin/env python3
"""Supplementary Data S1 to S9, as one Excel file and one TSV per table.

usage: supplementary_data.py <GenomeMaker folder> <out folder>
       (the GenomeMaker folder holds conf/, inputs/ and results_v1.2/)
env: python 3 with openpyxl
"""
import csv
import glob
import json
import os
import re
import sys
from collections import Counter, defaultdict
from multiprocessing import Pool

from openpyxl import Workbook
from openpyxl.cell.rich_text import CellRichText, TextBlock
from openpyxl.cell.text import InlineFont
from openpyxl.styles import Alignment, Font
from openpyxl.utils import get_column_letter

genomemaker, out_dir = sys.argv[1:3]
script_dir   = os.path.dirname(os.path.abspath(__file__))
repo         = os.path.join(script_dir, '..', '..', '..')
lists        = script_dir   # assembly names, mitogenomes and software
results      = os.path.join(genomemaker, 'results_v1.2')
release      = os.path.join(results, 'release_curation', 'Porites_sp_v1.2')
curation     = os.path.join(results, '10_release_curation', 'product_curation')
tree_results = os.path.join(repo, 'species_tree', 'results', 'Porites_sp_v1_2')
intro        = os.path.join(repo, 'introgression', 'results', 'Porites_sp_v1_2_nf')

new_species   = 'Porites sp. Indonesia'
new_accession = 'this study (BioProject PRJNA1548328)'
new_assembly  = 'Porites_sp_v1.2'
genome_name   = 'Porites_sp._Indonesia_ID_GA_Por_15'


# ---- reading

def read_rows(path, comment=None):
    """rows of a tab-separated file as lists"""
    with open(path) as handle:
        lines = [line.rstrip('\n') for line in handle if line.strip()]
    return [line.split('\t') for line in lines if not (comment and line.startswith(comment))]


def read_table(path, comment=None):
    """rows of a tab-separated file with a header as dictionaries"""
    header, *rows = read_rows(path, comment)
    header[0] = header[0].lstrip('#')
    return [dict(zip(header, row + [''] * (len(header) - len(row)))) for row in rows]


def read_decisions(path):
    """curation table of GenomeMaker: comments, a '# ' header and the rows"""
    rows = read_rows(path)
    first = next(i for i, row in enumerate(rows) if not row[0].startswith('#'))
    if first > 0 and len(rows[first - 1]) > 1:
        header, body = rows[first - 1], rows[first:]
        header[0] = header[0].lstrip('# ')
    else:
        header, body = rows[first], rows[first + 1:]
    return [dict(zip(header, row + [''] * (len(header) - len(row)))) for row in body if not row[0].startswith('#')]


def read_fasta(path):
    name, parts = None, []
    with open(path) as handle:
        for line in handle:
            if line.startswith('>'):
                if name:
                    yield name, ''.join(parts)
                name, parts = line[1:].split()[0], []
            else:
                parts.append(line.strip())
    yield name, ''.join(parts)


def fasta_lengths(path):
    return {name: len(seq) for name, seq in read_fasta(path)}


def contig_of(name):
    """contig name without the suffix added by purge_dups"""
    return re.sub(r'_\d+$', '', name)


# ---- Data S1 and S2: contigs removed by the filters and by manual curation

def read_blobtoolkit():
    """phylum, family, length, coverage and GC per polished contig"""
    folder = os.path.join(results, '03_filtering', 'blobtools', 'btk')

    def field(name):
        with open(os.path.join(folder, name + '.json')) as handle:
            return json.load(handle)

    def category(name):
        data = field(name)
        return [data['keys'][value] for value in data['values']]

    contigs = field('identifiers')['values']
    columns = zip(contigs, category('bestsumorder_phylum'), category('bestsumorder_family'),
                  field('length')['values'], field('coverage_cov')['values'], field('gc')['values'])
    return {contig: dict(phylum=phylum, family=family, length=int(length), coverage=round(coverage, 2), gc=round(gc, 4))
            for contig, phylum, family, length, coverage, gc in columns}


def blob_columns(blobs, name):
    blob = blobs[contig_of(name)]
    return dict(btk_phylum=blob['phylum'], btk_family=blob['family'], btk_coverage=blob['coverage'], btk_gc=blob['gc'])


def removed_by_filters(blobs):
    screens = os.path.join(results, '03c_screens', 'contigs')
    filtered = os.path.join(results, '03_filtering', 'filtered')
    host     = {row['identifiers'] for row in read_table(os.path.join(filtered, 'host_scaffolds.tsv'))}
    symbiont = {row['identifiers'] for row in read_table(os.path.join(filtered, 'symbiont_scaffolds.tsv'))}
    rows = []

    for contig in sorted(set(blobs) - host, key=lambda name: (name not in symbiont, name)):
        blob = blobs[contig]
        rows.append(dict(contig_id=contig, contig_length=blob['length'], step=1, stage='Taxonomic filter',
                         tool='BlobToolKit 4.4.4', removed_bp=blob['length'],
                         category='symbiont bin (family Symbiodiniaceae)' if contig in symbiont
                                  else 'phylum not Cnidaria / no-hit',
                         detail=f"best-hit phylum {blob['phylum']}; family {blob['family']}"))

    for contig, _, _, category, *partner in read_rows(os.path.join(results, '03b_purge_dups', 'dups.bed')):
        length = blobs[contig]['length']
        rows.append(dict(contig_id=contig, contig_length=length, step=2, stage='Haplotig / overlap purging',
                         tool='purge_dups', removed_bp=length, category=category,
                         partner_contig=partner[0] if partner else ''))

    for row in read_table(os.path.join(results, '03b_purge_dups', 'length_filter', 'length_removed.tsv')):
        rows.append(dict(contig_id=row['name'], contig_length=int(row['length']), step=3,
                         stage='Length filter (< 200 bp)', tool='length_filter.py', removed_bp=int(row['length'])))

    report = {row['seq_id']: row for row in read_table(glob.glob(os.path.join(screens, 'fcs_gx', '*.fcs_gx_report.txt'))[0],
                                                       comment='##')}
    for action in read_table(os.path.join(screens, 'screen_actions.tsv')):
        if action['status'] == 'applied' and action['action'] == 'EXCLUDE' and 'fcs_gx_report' in action['source']:
            hit = report[action['seq_or_feature']]
            length = int(hit['seq_len'])
            rows.append(dict(contig_id=action['seq_or_feature'], contig_length=length, step=4,
                             stage='Contamination screen', tool='FCS-GX 0.5.5', removed_bp=length,
                             category=f"EXCLUDE {hit['div']}",
                             detail=f"top taxon {hit['top_tax_name']}; "
                                    f"aggregate contaminant coverage {hit['agg_cont_cov']}%"))
    for row in rows:
        row.update(action='removed', range=f"1..{row['removed_bp']}", **blob_columns(blobs, row['contig_id']))
    return rows


def decision_text(reason):
    """reason of a screen decision without author, date and version"""
    reason = re.sub(r'^owner [\d-]+(?: \([^)]*\))?:\s*', '', reason)
    reason = re.sub(r'\s*\(v1\.\d[^)]*\)$', '', reason)
    return re.sub(r'^whole contig, (FCS-GX REVIEW \S+)$', r'\1 over the whole contig; excluded', reason)


def manual_curation(blobs):
    screens = os.path.join(results, '03c_screens', 'contigs')
    before  = fasta_lengths(os.path.join(results, '03b_purge_dups', 'length_filter', 'contigs.fasta'))
    after   = fasta_lengths(os.path.join(screens, 'screened', 'contigs.screened.fasta'))
    review  = {(row['seq'], row['start'], row['end']): row
               for row in read_table(os.path.join(screens, 'review', 'screen_review.tsv'))}
    trimmed = {row['seq_or_feature']: row['range'] for row in read_table(os.path.join(screens, 'screen_actions.tsv'))
               if row['status'] == 'applied' and row['action'] == 'TRIM_END'}
    rows = []

    for decision in read_decisions(os.path.join(genomemaker, 'conf', 'porites_screen_decisions_v1.2.tsv')):
        contig, start, end = decision['seq'], decision['start'], decision['end']
        hit, length = review[contig, start, end], before[contig]
        if decision['decision'] == 'exclude':
            action, bases, removed = 'removed', f'1..{length}', length
        elif decision['decision'] == 'trim':   # from the flagged span to the nearer contig end
            first, last = map(int, trimmed[contig].split('..'))
            bases = f'1..{last}' if first - 1 <= length - last else f'{first}..{length}'
            action, removed = 'trimmed', length - after[contig]
        else:
            action, bases, removed = 'kept', f'{start}..{end}', 0
        rows.append(dict(contig_id=contig, contig_length=length, step=4, stage='Contamination screen review',
                         tool=hit['source'] + ' + manual review', action=action, range=bases, affected_bp=removed,
                         category=f"{hit['source']} {hit['category']}",
                         detail=f"flagged {start}..{end}; {hit['detail']}", decision=decision_text(decision['reason']),
                         **blob_columns(blobs, contig)))

    with open(os.path.join(release, 'ncbi', 'submission-check', 'Contamination.txt')) as handle:
        hits = re.findall(r'^(\S+)\t(\d+)\t([\d.,]+)\t(\S+)', handle.read(), flags=re.M)
    for scaffold, length, spans, adaptor in hits:
        for span in spans.split(','):
            first, last = map(int, span.split('..'))
            rows.append(dict(contig_id=scaffold, contig_length=int(length), step=5,
                             stage='NCBI submission screen (SUB16576295)', tool='NCBI FCS-adaptor',
                             action='masked (N, same length)', range=span, affected_bp=last - first + 1,
                             category=adaptor, detail='internal span in sequence filled by TGS-GapCloser',
                             decision=f'FCS-adaptor hit ({adaptor}) inside sequence filled by TGS-GapCloser; masked with N'))
    return rows


# ---- Data S3: assembly statistics after each step

def n50(lengths):
    half, total = sum(lengths) / 2, 0
    for length in sorted(lengths, reverse=True):
        total += length
        if total >= half:
            return length


def sequence_composition(seq):
    """length, N bases, gaps, contigs, GC and soft-masked bases of one sequence"""
    runs = [match.span() for match in re.finditer('[Nn]+', seq)]
    edges = [0] + [edge for run in runs for edge in run] + [len(seq)]
    contigs = [end - start for start, end in zip(edges[::2], edges[1::2]) if end > start]
    return dict(length=len(seq), n=sum(end - start for start, end in runs),
                gaps=sum(start > 0 and end < len(seq) for start, end in runs), contigs=contigs,
                gc=sum(map(seq.count, 'GCgc')), soft=sum(map(seq.count, 'acgt')))


def assembly_statistics(path):
    sequences = [sequence_composition(seq) for _, seq in read_fasta(path)]
    total = {key: sum(seq[key] for seq in sequences) for key in ('length', 'n', 'gaps', 'gc', 'soft')}
    contigs = [length for seq in sequences for length in seq['contigs']]
    lengths = [seq['length'] for seq in sequences]
    known = total['length'] - total['n']
    return dict(sequences=len(sequences), length_bp=total['length'], n_bp=total['n'], gaps=total['gaps'],
                contigs=len(contigs), contig_n50=n50(contigs), scaffold_n50=n50(lengths), largest=max(lengths),
                gc_pct=round(100 * total['gc'] / known, 2), soft_masked_pct=round(100 * total['soft'] / known, 2))


busco_columns   = ['busco_C', 'busco_S', 'busco_D', 'busco_F', 'busco_M', 'busco_n']
quality_columns = busco_columns + ['merqury_qv', 'merqury_completeness']


def read_busco(path):
    with open(path) as handle:
        values = re.search(r'C:([\d.]+)%\[S:([\d.]+)%,D:([\d.]+)%\],F:([\d.]+)%,M:([\d.]+)%,n:(\d+)', handle.read())
    return dict(zip(busco_columns, values.groups()))


def read_merqury(prefix):
    return dict(merqury_qv=read_rows(prefix + '.qv')[0][3],
                merqury_completeness=read_rows(prefix + '.completeness.stats')[0][4])


def assembly_steps():
    def path(*parts):
        return os.path.join(results, *parts)

    def busco(folder, name):
        return read_busco(path(folder, 'qc', 'busco', name + '.anthozoa_odb12.short_summary.txt'))

    def merqury(folder, name):
        return read_merqury(path(folder, 'qc', 'merqury', name))

    purged = busco('03b_purge_dups', 'purged')
    final  = {**busco('03d_scaffolding', 'final'), **merqury('03d_scaffolding', 'final')}
    steps = [
        ('Contig assembly (Canu)', os.path.join(genomemaker, 'inputs', 'canu_2.contigs.fasta'),
         {**busco('04_polishing', 'prepolish'), **merqury('04_polishing', 'prepolish')}),
        ('Medaka polishing', path('04_polishing', 'medaka', 'medaka_polished.fasta'),
         {**busco('04_polishing', 'postpolish'), **merqury('04_polishing', 'postpolish')}),
        ('BlobToolKit taxonomic filter (host bin)', path('03_filtering', 'filtered', 'host_assembly.fasta'),
         busco('03_filtering', 'filtered')),
        ('purge_dups', path('03b_purge_dups', 'purged.fasta'), purged),
        ('Length filter (>= 200 bp)', path('03b_purge_dups', 'length_filter', 'contigs.fasta'), purged),
        ('Contamination screens (FCS-GX, FCS-adaptor, VecScreen)',
         path('03c_screens', 'contigs', 'screened', 'contigs.screened.fasta'), {}),
        ('RagTag scaffolding', path('03d_scaffolding', 'ragtag.scaffold.fasta'), {}),
        ('TGS-GapCloser gap filling', path('03e_gapfill', 'tgsgapcloser', 'tgs.scaff_seqs'), {}),
        ('Medaka polishing of the gap-filled scaffolds', path('03e_gapfill', 'medaka', 'medaka_polished.fasta'), final),
        ('Sorting and renaming (funannotate sort)', path('03d_scaffolding', 'sorted', 'clean_sorted.fasta'), final),
        ('Release (6 NCBI adaptor spans, 176 bp, masked with N)',
         os.path.join(release, 'genome', genome_name + '.scaffolds.fa'), final),
    ]
    with Pool(4) as pool:
        statistics = pool.map(assembly_statistics, [fasta for _, fasta, _ in steps], chunksize=1)
    return [dict(step=number, stage=stage, **stats, **{column: quality.get(column, 'NA') for column in quality_columns})
            for number, ((stage, _, quality), stats) in enumerate(zip(steps, statistics), start=1)]


# ---- Data S4: annotation features removed or edited

refine_stages = [   # start of the category in refine_report.tsv, stage, feature
    ('merge_', 'Gene merges (AGAT) checked', 'gene'),
    ('split_island', 'Genes split at assembly gaps', 'gene'),
    ('split_gene', 'Genes split at assembly gaps', 'gene'),
    ('split_', 'Genes split at assembly gaps', 'mRNA'),
    ('split', 'Genes split at assembly gaps', 'gene'),
    ('tx_dropped', 'Transcripts removed', 'mRNA'),
    ('cds_replaced', 'Transcripts edited', 'CDS'),
    ('gene_dropped', 'Transcripts removed', 'gene'),
    ('trna_', 'tRNA set', 'tRNA'),
    ('rfam_', 'ncRNA set (Rfam)', 'ncRNA'),
]
refine_actions = {'merge_undone': 'kept separate', 'merge_added': 'merged', 'split': 'split',
                  'split_gene_at_cds_gap': 'split', 'split_island_own_gene': 'moved to own gene'}


def edit_text(reason):
    """reason of a transcript edit without version IDs, groups and dates"""
    reason = re.sub(r'\s*\((?:v1\.\d [^)]*|group \d+|added [\d-]+)\)', '', reason)
    reason = reason.replace('(ONT, v1.1 g19235)', '(ONT)')
    return reason.replace('gives the v1.1 g33887.t2 isoform (447 bp)', 'gives a 447 bp isoform')


def introns(cds):
    """'a-b,c-d' coding segments -> introns"""
    segments = [tuple(map(int, segment.split('-'))) for segment in cds.split(',')]
    return [f'{left[1] + 1}-{right[0] - 1}' for left, right in zip(segments, segments[1:])]


def changed_intron(detail):
    """'old CDS -> new CDS; ...' -> 'intron old → new'"""
    old, new = (introns(cds.strip()) for cds in detail.split(';')[0].split('->'))
    lost   = [intron for intron in old if intron not in new]
    gained = [intron for intron in new if intron not in old]
    return f'intron {lost[0]} → {gained[0]}'


def structure_edits(splits, locus_tags):
    """gene models, transcripts, tRNAs and ncRNAs changed by the structural refinement"""
    transcripts, final_genes = {}, defaultdict(set)
    for row in read_table(os.path.join(release, 'annotation', 'extra', 'id_map.tsv')):
        transcripts[row['refined_transcript']] = row['final_gene'], row['final_transcript']
        final_genes[row['refined_gene']].add(row['final_gene'])
    for gene, tag in locus_tags.items():
        final_genes[gene].add(tag)
    for row in splits:
        if row['final_gene']:
            final_genes[row['refined_gene']].add(row['final_gene'])

    def final_ids(name):
        if name in transcripts:
            return transcripts[name]
        return ';'.join(sorted(set().union(*(final_genes[gene] for gene in name.split(','))))), ''

    reasons = {row['transcript']: row['reason'] for row in
               read_decisions(os.path.join(genomemaker, 'conf', 'porites_transcript_edits_v1.2.tsv'))}
    rows = []
    for row in read_table(os.path.join(release, 'qc', 'refine_report.tsv')):
        category, name, detail = row['category'], row['id'], row['detail']
        if category == 'COUNT' or category.startswith('utr_'):
            continue
        stage, feature = next((stage, feature) for start, stage, feature in refine_stages if category.startswith(start))
        replaced = category.startswith('cds_replaced')
        action = 'replaced CDS' if replaced else refine_actions.get(category, 'removed')
        manual = category.endswith('manual_edit')
        if manual:
            reason = edit_text(reasons[name])
            detail = f'{changed_intron(detail)}; {reason}' if replaced else reason
        gene, transcript = ('', '') if action == 'removed' else final_ids(name)
        rows.append(dict(curation='manual' if manual else 'automatic', stage=stage, feature=feature, action=action,
                         category=category, original_id=name, final_gene=gene, final_transcript=transcript, detail=detail))
    return rows


def transcript_edits(splits):
    """isoforms removed by the isoform filter and transcripts changed at assembly gaps"""
    rows = []
    for row in splits:
        if row['status'] == 'dropped' and row['cut_gaps'].startswith('isoform_'):
            rows.append(dict(stage='Isoform filter', action='removed', category=row['cut_gaps'],
                             original_id=row['old_transcript'], detail=f"gene {row['refined_gene']}"))
        elif row['status'] in ('protein_changed', 'moved_unchanged'):
            rows.append(dict(stage='Genes split at assembly gaps', category=f"split_{row['status']}",
                             action='CDS cut at gap' if row['status'] == 'protein_changed' else 'moved to new gene, unchanged',
                             original_id=row['old_transcript'], final_gene=row['final_gene'],
                             final_transcript=row['final_transcript'], detail=f"gaps {row['cut_gaps']}"))
    return [dict(curation='automatic', feature='mRNA', **row) for row in rows]


def rrna_removed():
    rows = []
    for row in read_table(os.path.join(release, 'annotation', 'extra', 'rrna_decisions.tsv')):
        if row['action'] == 'drop':
            place = f"{row['seqid']}:{row['start']}-{row['end']}({row['strand']})"
            rows.append(dict(curation='automatic', stage='rRNA check (release)', feature='rRNA', action='removed',
                             category='rrna_drop', original_id=row['locus_tag'],
                             detail=f"{row['product']} {place}; {row['length']} of {row['model_length']} bp ({row['pct_model']}%)"))
    return rows


def product_names(locus_tags):
    rows = []
    for row in read_table(os.path.join(release, 'qc', 'product_curation.tsv')):
        if row['gene'] not in locus_tags:   # not in the release
            continue
        if row['action'] != 'fix':
            action = 'set to hypothetical protein'
        elif row['old_product'] != row['new_product']:
            action = 'product renamed'
        else:
            action = 'product kept, gene symbol set'
        new_product = row['new_product'] or 'hypothetical protein'
        rows.append(dict(curation='manual' if row['source'].startswith('draft') else 'automatic', stage='Product names',
                         feature='gene', action=action, category=f"product_{row['action']}", original_id=row['gene'],
                         final_gene=locus_tags[row['gene']],
                         detail=f"symbol {row['symbol'] or '-'}: '{row['old_product']}' → '{new_product}'; {row['source']}"))
    return rows


def annotation_edits():
    splits = read_table(os.path.join(release, 'annotation', 'extra', 'splits.tsv'))
    locus_tags = {row['refined_gene']: row['locus_tag'] for row in read_table(os.path.join(curation, 'locus_tag_map.tsv'))}
    rows = (structure_edits(splits, locus_tags) + transcript_edits(splits) + rrna_removed() + product_names(locus_tags))
    return sorted(rows, key=lambda row: (row['curation'] != 'manual', row['stage'], row['category']))


# ---- Data S5, S6 and S8: genomes of the species trees, the mitogenome tree and the introgression analyses

def species_tree_genomes(genomes):
    rows = []
    for row in read_table(os.path.join(repo, 'species_tree', 'genomes.tsv')):
        folder = os.path.join(tree_results, '01_busco', 'busco_' + row['name'])
        with open(glob.glob(os.path.join(folder, 'short_summary.specific.*.json'))[0]) as handle:
            busco = json.load(handle)
        scores = busco['results']
        rows.append(dict(genomes[row['accession']], busco_version=busco['versions']['busco'],
                         busco_lineage=busco['lineage_dataset']['name'], busco_C=scores['Complete percentage'],
                         busco_S=scores['Single copy percentage'], busco_D=scores['Multi copy percentage'],
                         busco_F=scores['Fragmented percentage'], busco_M=scores['Missing percentage'],
                         busco_n=scores['n_markers']))
    return rows


def mitogenome_tree_genomes():
    lengths = {}
    for row in read_table(os.path.join(intro, '10_mitogenome', 'mito_sources.tsv')):
        accession = re.search(r'mitogenome\.fasta|\w+\.\d', row['source']).group()
        lengths[accession.replace('mitogenome.fasta', new_accession)] = int(row['length'])
    listed = read_table(os.path.join(lists, 'mitogenomes.tsv'))
    if {row['accession'] for row in listed} | {new_accession} != set(lengths):
        sys.exit('supplementary_data/mitogenomes.tsv does not list the sequences of the mitogenome tree')
    rows = [dict(species=new_species, accession=new_accession, assembly_name=new_assembly, assembly_accession='-',
                 source='this study')] + listed
    return [{'species': row['species'], 'accession': row['accession'], 'assembly name': row['assembly_name'],
             'assembly accession': row['assembly_accession'], 'source': row['source'],
             'length_bp': lengths[row['accession']]} for row in rows]


def introgression_genomes(genomes):
    alignments = {row['name']: row for row in read_table(os.path.join(intro, '03_reference_alignment', 'alignment_stats.tsv'))}
    rows = [dict(genomes[''], role='target', minimap2_preset='-', aligned_variants='-', callable_bp='-')]
    for row in read_table(os.path.join(repo, 'introgression', 'references.tsv')):
        if row['role'] != 'extra':
            alignment = alignments[row['name']]
            rows.append(dict(genomes[row['accession']], role=row['role'], minimap2_preset=alignment['preset'],
                             aligned_variants=alignment['variants'], callable_bp=alignment['callable_bp']))
    return rows


# ---- Data S7: chromosome-scale scaffolds

def chromosome_scaffolds():
    chromosomes = {}
    with open(os.path.join(genomemaker, 'inputs', 'Plobata1_GCA_973946955.1.fna')) as handle:
        for line in handle:
            if line.startswith('>') and 'chromosome: ' in line:
                chromosomes[line[1:].split()[0]] = re.search(r'chromosome: (\S+)', line).group(1)

    references = {row['final_name']: row['input_name'].replace('_RagTag', '')
                  for row in read_table(os.path.join(release, 'genome', 'scaffold_name_map.tsv'))
                  if row['input_name'].startswith('OZ')}
    composition = {name: sequence_composition(seq)
                   for name, seq in read_fasta(os.path.join(release, 'genome', genome_name + '.scaffolds.fa'))
                   if name in references}

    features, coding_genes = defaultdict(Counter), defaultdict(set)
    for scaffold, _, feature, *_, attributes in read_rows(os.path.join(release, 'annotation', genome_name + '.gff3'), '#'):
        features[scaffold][feature] += 1
        if feature == 'mRNA':
            coding_genes[scaffold].add(re.search(r'Parent=([^;]+)', attributes).group(1))

    rows = []
    for scaffold, reference in references.items():
        seq = composition[scaffold]
        known = seq['length'] - seq['n']
        rows.append(dict(scaffold=scaffold, length_bp=seq['length'], reference_sequence=reference,
                         reference_chromosome=chromosomes[reference], gc_pct=round(100 * seq['gc'] / known, 2),
                         n_bp=seq['n'], gaps=seq['gaps'], soft_masked_pct=round(100 * seq['soft'] / known, 2),
                         protein_coding_genes=len(coding_genes[scaffold]), mrnas=features[scaffold]['mRNA'],
                         trna_rrna_ncrna=sum(features[scaffold][kind] for kind in ('tRNA', 'rRNA', 'ncRNA'))))
    return rows


# ---- writing

file_names = {
    'S1': 'contigs_removed_by_filters',
    'S2': 'manual_curation',
    'S3': 'assembly_steps',
    'S4': 'annotation_edits',
    'S5': 'species_tree_genomes',
    'S6': 'mitogenome_tree_genomes',
    'S7': 'chromosome_scaffolds',
    'S8': 'introgression_genomes',
    'S9': 'software_and_databases',
}
blob_names = ['btk_phylum', 'btk_family', 'btk_coverage', 'btk_gc']
genome_names = ['species', 'accession', 'assembly_name']
columns = {
    'S1': ['contig_id', 'contig_length', 'step', 'stage', 'tool', 'action', 'range', 'removed_bp', 'category', 'detail',
           'partner_contig'] + blob_names,
    'S2': ['contig_id', 'contig_length', 'step', 'stage', 'tool', 'action', 'range', 'affected_bp', 'category', 'detail',
           'decision'] + blob_names,
    'S3': ['step', 'stage', 'sequences', 'length_bp', 'n_bp', 'gaps', 'contigs', 'contig_n50', 'scaffold_n50', 'largest',
           'gc_pct', 'soft_masked_pct'] + quality_columns,
    'S4': ['curation', 'stage', 'feature', 'action', 'category', 'original_id', 'final_gene', 'final_transcript', 'detail'],
    'S5': genome_names + ['assembly_level', 'busco_version', 'busco_lineage'] + busco_columns,
    'S6': ['species', 'accession', 'assembly name', 'assembly accession', 'source', 'length_bp'],
    'S7': ['scaffold', 'length_bp', 'reference_sequence', 'reference_chromosome', 'gc_pct', 'n_bp', 'gaps',
           'soft_masked_pct', 'protein_coding_genes', 'mrnas', 'trna_rrna_ncrna'],
    'S8': genome_names + ['role', 'minimap2_preset', 'aligned_variants', 'callable_bp'],
    'S9': ['type', 'name', 'version', 'commit', 'date', 'container_or_source', 'used_in'],
}


def write_tsv(name, rows):
    with open(os.path.join(out_dir, f'Data_{name}_{file_names[name]}.tsv'), 'w', newline='') as handle:
        writer = csv.DictWriter(handle, columns[name], delimiter='\t', lineterminator='\n', restval='',
                                extrasaction='ignore')
        writer.writeheader()
        writer.writerows(rows)


def rich_text(text, bold=False):
    """species names in italics; only the genus for 'Porites sp.'"""
    parts = re.split(r'((?:Porites|Acropora) (?!sp\.)[a-z]+|Porites(?= sp\.))', text)
    return [TextBlock(InlineFont(b=bold, i=index % 2 == 1), part) for index, part in enumerate(parts) if part]


def cell_value(column, value):
    if column == 'species':
        return CellRichText(*rich_text(value))
    if column != 'version' and re.fullmatch(r'-?\d+(\.\d+)?', str(value)):
        return float(value) if '.' in str(value) else int(value)
    return value


def write_sheet(workbook, name, title, description, rows):
    sheet = workbook.create_sheet(f'Data {name}')
    header = columns[name]
    last_column = get_column_letter(len(header))
    sheet['A1'] = CellRichText(*rich_text(f'Data {name}. {title}.', bold=True), *rich_text(' ' + description))
    sheet['A1'].alignment = Alignment(wrap_text=True, vertical='top')
    sheet.merge_cells(f'A1:{last_column}1')
    sheet.append(header)
    for cell in sheet[2]:
        cell.font = Font(bold=True)
    for row in rows:
        sheet.append([cell_value(column, row.get(column, '')) for column in header])
    sheet.freeze_panes = 'A3'
    sheet.auto_filter.ref = f'A2:{last_column}{len(rows) + 2}'
    widths = [max(8, min(60, max(len(str(row.get(column, ''))) for row in rows + [{column: column}]) + 2))
              for column in header]
    for number, width in enumerate(widths, start=1):
        sheet.column_dimensions[get_column_letter(number)].width = width
    sheet.row_dimensions[1].height = 15 * (len(title + description) // int(sum(widths)) + 2)


def main():
    os.makedirs(out_dir, exist_ok=True)
    blobs = read_blobtoolkit()
    genomes = {row['accession']: row for row in read_table(os.path.join(lists, 'genomes.tsv'))}
    genomes[''] = dict(species=new_species, accession=new_accession, assembly_name=new_assembly, assembly_level='Scaffold')

    mitogenomes = mitogenome_tree_genomes()
    sites = len(next(read_fasta(os.path.join(intro, '10_mitogenome', 'mito_aln.fasta')))[1])
    software = read_table(os.path.join(lists, 'software.tsv'))
    kinds = Counter(row['type'] for row in software)

    tables = {
        'S1': ('Contigs removed from the assembly by the automatic filters',
               'Contigs removed by the automatic filters, one row per contig (17,992 contigs, 100.06 Mb). BlobToolKit '
               'taxonomic filter: 184 contigs (1.12 Mb), 59 in the Symbiodiniaceae bin and 125 with a best hit outside '
               'Cnidaria. purge_dups: 17,638 contigs (97.87 Mb): HAPLOTIG 14,005, JUNK 2,699, REPEAT 877, HIGHCOV 57. '
               'Length filter (< 200 bp): 0 contigs. FCS-GX EXCLUDE: 170 contigs (1.06 Mb). Not listed per contig: '
               'TGS-GapCloser joined 5,961 contig pairs directly and trimmed 8,580,604 bp of overlapping contig ends.',
               removed_by_filters(blobs)),
        'S2': ('Contigs and regions removed, trimmed, masked or kept by manual curation',
               'Manual decisions on the contamination-screen hits and the NCBI screen of the submission. One row per '
               'decision: 72 contigs removed (FCS-GX REVIEW, alveolates; 0.55 Mb); 11 contig ends trimmed (1 FCS-GX '
               'REVIEW, 10 VecScreen Moderate; 2,307 bp), trimmed from the flagged span to the nearer contig end; 7 '
               'internal VecScreen Moderate hits kept; 6 adaptor spans (176 bp) in sequence filled by TGS-GapCloser '
               'masked with N in the release scaffolds.',
               manual_curation(blobs)),
        'S3': ('Assembly statistics after each pipeline step',
               'Sequence statistics of the assembly after each pipeline step. Statistics were computed from the FASTA '
               'file of each step. BUSCO (anthozoa_odb12, n = 3649) and Merqury values are given for the assembly they '
               'were measured on. NA when the metric was not measured at the step.',
               assembly_steps()),
        'S4': ('Annotation features removed or edited',
               'Gene models, transcripts, tRNAs, ncRNAs, rRNAs and product names removed or changed between the BRAKER4 '
               '/ tRNAscan-SE / Rfam annotation. Manual: Product names 23; Transcripts edited 2; Transcripts removed 3. '
               'Automatic: Gene merges (AGAT) checked 63; Genes split at assembly gaps 404; Isoform filter 2,725; Product '
               'names 2,571; Transcripts removed 154; ncRNA set (Rfam) 72; rRNA check (release) 18; tRNA set 1,250. '
               'Rule-based edits, counts only: 3′ UTRs equal to the stop codon removed 41,306; 3′ UTRs trimmed at the '
               'stop codon 5,716; UTR pieces removed 1,265; tRNA pseudogenes moved out of the main annotation 3,594; '
               'gene-symbol copy suffixes removed 5,562; EC numbers removed from hypothetical proteins 2,933, completed '
               'with "-" 258, removed as not valid 8; CDS product variants removed 1,165; mRNA spans set to the exon '
               'extent 2,125.',
               annotation_edits()),
        'S5': ('Genomes used for the species trees',
               'BUSCO completeness (anthozoa_odb12) of each of the 16 genomes. Loci: BUSCO genes complete and '
               'single-copy in every genome of the set. Total: 1,247 loci. Trees rooted on Acropora muricata.',
               species_tree_genomes(genomes)),
        'S6': ('Genomes used for the mitogenome tree',
               f'Alignment: {sites:,} sites from {len(mitogenomes)} complete mitogenomes. -, mitogenome deposited '
               'separately, not as part of a genome assembly.',
               mitogenomes),
        'S7': ('Porites sp. Indonesia genome chromosome-to-scaffold map',
               'The 14 scaffolds RagTag placed on the 14 chromosomes of Porites lobata (GCA_973946955.1): 413,704,152 bp, '
               '71.1% of the final assembly.',
               chromosome_scaffolds()),
        'S8': ('Genomes used in the introgression analyses',
               'Role of each genome: parent1 and parent2, putative parental species; outgroup, used in the D-statistics '
               'and Twisst. Variants and callable bases come from the alignment of each genome to the 14 scaffolds '
               '≥ 10 Mb of Porites sp. Indonesia.',
               introgression_genomes(genomes)),
        'S9': ('Software, databases and reference sequences',
               f'{kinds["software"]} software, {kinds["software (BRAKER4)"]} tools run by BRAKER4, '
               f'{kinds["database / reference"]} databases and reference sequences. "-": not applicable.',
               software),
    }
    workbook = Workbook()
    workbook.remove(workbook.active)
    for name, (title, description, rows) in tables.items():
        write_tsv(name, rows)
        write_sheet(workbook, name, title, description, rows)
        print(f'Data {name}: {len(rows):,} rows')
    workbook.save(os.path.join(out_dir, 'Supplementary_Data_S1-S9.xlsx'))


if __name__ == '__main__':
    main()
