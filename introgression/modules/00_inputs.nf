// modules/00_inputs.nf -- Inputs: the target assembly (indexed) and the scaffold set. The reference panel
// (references.tsv) is read in ../main.nf, so a panel change does not change target.fa and with it the cached
// mapping, Clair3 and phasing.
// Included by ../main.nf; results layout: the output block there.

process INPUTS {
    container params.tools_container

    input:
    path fasta, stageAs: 'input/*'
    path scaffolds

    output:
    tuple path('target.fa'), path('target.fa.fai'), emit: target
    path 'scaffolds.bed', emit: bed

    script:
    def bed = scaffolds.name != 'NO_SCAFFOLDS' ?
        "cp ${scaffolds} scaffolds.bed" :
        "awk -v m=${params.min_scaffold_len} '\$2>=m {print \$1\"\\t0\\t\"\$2}' target.fa.fai > scaffolds.bed"
    """
    ln -s \$(readlink -f ${fasta}) target.fa
    samtools faidx target.fa
    ${bed}
    [ -s scaffolds.bed ] || { echo "empty scaffold set" >&2; exit 1; }
    """

    stub:
    """
    printf '>s1\\nACGT\\n' > target.fa; printf 's1\\t4\\t4\\t4\\t5\\n' > target.fa.fai
    printf 's1\\t0\\t4\\n' > scaffolds.bed
    """
}
