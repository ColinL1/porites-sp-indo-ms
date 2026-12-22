#!/usr/bin/env bash
# Gene IDs that funannotate annotate can match to its annotations; transcript IDs stay as they are.
# usage: funannotate_gene_ids.sh <models.gff3> <genome name> > out.gff3
#
# funannotate 1.8.17 (library.getGeneBasename) keeps only the annotations of proteins whose ID starts with a base
# taken from the header "<transcript> <gene>":
#   "_" in the gene ID: the header up to its first "_"
#   "-" in the gene ID: the gene ID up to its first "-"
#   otherwise:          the gene ID
#
# New gene IDs:
#   transcript with "-" (NCBI, "rna-XM_1"):   "<genome>-<gene ID>" with "." for "_"; unique across genomes
#   other transcripts (funannotate, "g1.t2"): the transcript ID without ".tN" ("g1")
set -euo pipefail

gff=$1
genome=${2//_/.}

awk -F'\t' -v OFS='\t' -v genome="$genome" '
function prefixed(id) {
    gsub(/_/, ".", id)
    return genome "-" id
}
function new_id(id) {
    return (id in short_id) ? short_id[id] : prefixed(id)
}
function attr(key,   n, a, i) {
    n = split($9, a, ";")
    for (i = 1; i <= n; i++) if (index(a[i], key "=") == 1) return substr(a[i], length(key) + 2)
    return ""
}

{ first_pass = (NR == FNR) }

# every line that is not a gene or a transcript stays as it is
/^#/ || $3 !~ /^(gene|mRNA|tRNA|rRNA)$/ {
    if (!first_pass) print
    next
}

# first pass: short gene IDs from the transcript IDs
first_pass {
    if ($3 == "gene") next
    transcript = attr("ID")
    if (transcript !~ /-/) {
        gene = transcript
        sub(/\.t[0-9]+$/, "", gene)
        if (gene == transcript) {
            print "cannot derive a gene ID for transcript " transcript > "/dev/stderr"
            exit 1
        }
        short_id[attr("Parent")] = gene
    }
    next
}

# second pass: genes, then the Parent of each transcript
$3 == "gene" {
    $9 = "ID=" new_id(attr("ID"))
    print
    next
}
{
    parent = "Parent=" new_id(attr("Parent"))
    n = split($9, a, ";")
    $9 = a[1]
    for (i = 2; i <= n; i++) $9 = $9 ";" (index(a[i], "Parent=") == 1 ? parent : a[i])
    print
}
' "$gff" "$gff"
