// modules/inputs.nf -- The target: assembly (+ mitogenome, renamed 'mito'), indexed.

process TARGET_FASTA {
    container 'community.wave.seqera.io/library/python_pysam:c55cdf8461be52e7'

    input:
    path fasta, stageAs: 'input/assembly.fa'
    path mito, stageAs: 'input/*'

    output:
    tuple path('target.fa'), path('target.fa.fai')

    script:
    def addMito = mito.name != 'NO_MITO' ? "awk '/^>/{print \">mito\"; next} {print}' ${mito} >> target.fa" : ''
    """
    cat ${fasta} > target.fa
    ${addMito}
    python -c "import pysam; pysam.faidx('target.fa')"
    """
}
