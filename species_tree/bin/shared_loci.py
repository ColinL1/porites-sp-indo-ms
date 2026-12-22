#!/usr/bin/env python3
"""Protein FASTA of every BUSCO locus that is single-copy in all genomes.

usage: shared_loci.py <lineage> <outdir> <name=busco_dir> ...
"""
import os
import sys


def read_sequence(path):
    with open(path) as handle:
        return ''.join(line.strip() for line in handle if not line.startswith('>'))


lineage, outdir = sys.argv[1:3]
genomes = dict(arg.split('=', 1) for arg in sys.argv[3:])
os.makedirs(outdir, exist_ok=True)

single_copy_dirs = {}
loci_per_genome = []
for name, busco_dir in genomes.items():
    path = os.path.join(busco_dir, f'run_{lineage}', 'busco_sequences', 'single_copy_busco_sequences')
    if not os.path.isdir(path):
        sys.exit(f'ERROR: {path} not found for {name}')
    single_copy_dirs[name] = path
    loci_per_genome.append({f.removesuffix('.faa') for f in os.listdir(path) if f.endswith('.faa')})

shared = sorted(set.intersection(*loci_per_genome))

for locus in shared:
    with open(os.path.join(outdir, f'{locus}.fasta'), 'w') as out:
        for name, path in single_copy_dirs.items():
            sequence = read_sequence(os.path.join(path, f'{locus}.faa'))
            out.write(f'>{name}\n{sequence}\n')

with open(os.path.join(outdir, 'shared_genes.txt'), 'w') as out:
    out.write('\n'.join(shared) + '\n')

print(f'{len(shared)} loci complete and single-copy in all {len(genomes)} genomes')
