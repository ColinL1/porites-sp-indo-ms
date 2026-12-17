// modules/phylo.nf -- Where the target falls in each gene tree (TREE_SUMMARY; the full module with MAFFT, trimAl and
// IQ-TREE is in archive/modules/phylo.nf, main_markers.nf).

process TREE_SUMMARY {
    tag "${locus}"
    container 'community.wave.seqera.io/library/python_dendropy:8fe75910d8edd8b8'

    input:
    tuple val(locus), path(tree), path(aln)
    path meta

    output:
    path "${locus}.placement.tsv", emit: placement
    path "${locus}.distances.tsv", emit: distances

    script:
    """
    tree_summary.py --locus ${locus} --tree ${tree} --aln ${aln} --meta ${meta} --name ${params.name}
    """
}
