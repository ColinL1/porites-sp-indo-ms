#!/usr/bin/env python3
"""Protein files for ProteinOrtho, written and named as by funannotate compare 1.8.17.

usage: gbk_to_proteinortho.py <outdir> <gbk>...   (inside the funannotate image)

Outputs: <name>.faa, <name>.gff and <name>.transcripts.fa per genome; the names on stdout, in input order.
<name> is <organism>[_<isolate>] of the GenBank file, with "-1" added to a repeated name.
"""
import os
import sys

import funannotate.library as lib

outdir = sys.argv[1]
gbks = sys.argv[2:]

lib.setupLogging("gbk_to_proteinortho.log")   # needed by the library functions
os.makedirs(outdir, exist_ok=True)

names = []
for gbk in gbks:
    organism, isolate = lib.genomeStats(gbk)[:2]
    name = organism.replace(" ", "_")
    if isolate:
        name += "_" + isolate
    if name in names:
        name += "-1"
    names.append(name)
    lib.gb2proteinortho(gbk, outdir, name)
    print(name)
