// modules/alleles.nf -- The target's two alleles per nuclear locus: SNVs phased with WhatsHap, applied to the locus span.

process WHATSHAP_PHASE {
    tag "${params.name}"
    container 'quay.io/biocontainers/whatshap:2.8--py311he264feb_0'

    input:
    tuple path(snvs), path(tbi)
    tuple path(target), path(fai)
    tuple path(bam), path(bai)

    output:
    path 'phased.vcf.gz'

    script:
    """
    whatshap phase --ignore-read-groups -o phased.vcf.gz --reference ${target} ${snvs} ${bam}
    """
}

process LOCUS_ALLELES {
    container 'community.wave.seqera.io/library/python_pysam:c55cdf8461be52e7'

    input:
    path beds
    path loci
    tuple path(target), path(fai)
    path phased

    output:
    path 'target_*.fa', emit: fasta
    path 'alleles.tsv', emit: table

    script:
    """
    python -c "import pysam; pysam.tabix_index('${phased}', preset='vcf', force=True, keep_original=True)"
    locus_alleles.py --beds ${beds} --loci ${loci} --fasta ${target} --vcf ${phased} --name ${params.name}
    """
}
