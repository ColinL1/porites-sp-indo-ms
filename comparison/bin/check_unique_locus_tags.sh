#!/usr/bin/env bash
# Stops if two genomes share a locus tag: funannotate compare pools its annotations by locus tag.
# usage: check_unique_locus_tags.sh <gbk>...
set -euo pipefail

tags=$(mktemp)   # locus tag, file
trap 'rm -f "$tags"' EXIT
for gbk in "$@"; do
    grep -h -o '/locus_tag="[^"]*"' "$gbk" | sort -u | sed "s|\$|\t$(basename "$gbk")|" >> "$tags"
done

shared=$(cut -f1 "$tags" | sort | uniq -d)
if [ -n "$shared" ]; then
    echo "ERROR: locus tags used by more than one genome ($(echo "$shared" | wc -l) tags), e.g.:" >&2
    { echo "$shared" | head -5 || true; } | while read -r tag; do
        echo "  $tag  in: $(grep -F "$tag"$'\t' "$tags" | cut -f2 | tr '\n' ' ')" >&2
    done
    exit 1
fi
echo "locus tags unique across $# genomes ($(wc -l < "$tags") tags)"
