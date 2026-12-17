// modules/hellberg.nf -- The Hellberg et al. 2016 analysis with the target added: that study's sequences of its
// five nuclear markers, PRANK alignments, RAxML-NG gene trees rooted on the outgroup species, POFAD distances
// between individuals and their NeighborNet.

process HELLBERG_SET {
    tag "${locus}"
    container 'community.wave.seqera.io/library/python:3.12.13--bf5c18fa662d47d8'

    input:
    tuple val(locus), path(refs), path(target_seqs)
    path meta

    output:
    tuple val(locus), path("${locus}.set.fa"), emit: fasta
    tuple val(locus), path("${locus}.outgroup.txt"), emit: outgroup

    script:
    """
    hellberg_set.py --locus ${locus} --refs ${refs} --target ${target_seqs} --meta ${meta} \\
        --source ${params.hellberg_source} --outgroup ${params.hellberg_outgroup}
    """
}

process PRANK {
    tag "${locus}"
    container 'quay.io/biocontainers/prank:170427--h9948957_1'

    input:
    tuple val(locus), path(seqs)

    output:
    tuple val(locus), path("${locus}.best.fas")

    script:
    // phylogeny-aware alignment (Hellberg et al. 2016 used PRANKSTER, the PRANK GUI); +F: insertions are
    // never matched to later insertions (recommended for indel-rich non-coding sequence)
    """
    prank -d=${seqs} -o=${locus} -DNA +F -once > prank.log 2>&1 || { tail -n 20 prank.log >&2; exit 1; }
    """
}

process RAXML_NG {
    tag "${locus}"
    container 'quay.io/biocontainers/raxml-ng:1.2.2--h6747034_2'

    input:
    tuple val(locus), path(aln), path(outgroup)

    output:
    tuple val(locus), path("${locus}.treefile"), emit: tree
    path "${locus}.raxml.{bestTree,support,bestModel,log}", emit: files

    script:
    """
    og=\$(cat ${outgroup})
    raxml-ng --all --msa ${aln} --model ${params.hellberg_model} --bs-trees ${params.hellberg_bootstraps} \\
        --seed ${params.seed} --threads ${task.cpus} --prefix ${locus} \${og:+--outgroup \$og}
    # the tree with bootstrap support, named as the IQ-TREE trees of main_markers.nf for the plot script
    cp ${locus}.raxml.support ${locus}.treefile
    """
}

process POFAD {
    tag "${set}"
    container 'community.wave.seqera.io/library/python:3.12.13--bf5c18fa662d47d8'

    input:
    tuple val(set), path(alns, stageAs: 'alns/*')     // set: all_loci, or without_<loci> (a check)
    path meta

    output:
    tuple val(set), path("${set}/pofad_standardized.tsv"), path("${set}/pofad_individuals.tsv"), emit: matrix
    path "${set}/pofad_*.{tsv,nex,log}", emit: files

    script:
    """
    mkdir ${set}
    ( cd ${set} && pofad.py --alns ../alns/* --meta ../${meta} --name ${params.name} \
        --min_loci ${params.hellberg_min_loci} 2> pofad.log ) || { cat ${set}/pofad.log >&2; exit 1; }
    cat ${set}/pofad.log >&2
    """
}

process PLOT_NETWORK {
    tag "${set}"
    container 'community.wave.seqera.io/library/r-base_r-ape_r-phytools_r-phangorn:be3443325fe730fa'

    input:
    tuple val(set), path(matrix), path(individuals)

    output:
    path "${set}/pofad_network_*.{pdf,png}"

    script:
    """
    mkdir ${set} && cd ${set}
    plot_network.R ${params.name} ../${matrix} ../${individuals} ${params.hellberg_outgroup} ${set}
    """
}

process PLOT_HELLBERG_TREES {
    container 'community.wave.seqera.io/library/r-base_r-ape_r-phytools_r-phangorn:be3443325fe730fa'

    input:
    path trees, stageAs: 'trees/*'     // <locus>.treefile (RAxML-NG, bootstrap support)
    path meta

    output:
    path 'gene_tree_*.{pdf,png}'

    script:
    """
    TREE_OUTGROUP=${params.hellberg_outgroup} SUPPORT_NAME=bootstrap \\
        plot_marker_trees.R ${params.name} ${meta} NONE NONE trees/*.treefile
    """
}
