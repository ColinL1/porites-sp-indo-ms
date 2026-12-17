// modules/ont.nf -- ONT reads of the target mapped to its own assembly and SNVs called (Clair3).
// MAP_READS, CLAIR3 and SNV_FILTER as in ../introgression/modules/01_heterozygosity.nf, one container each.

process MAP_READS {
    tag "${params.name}"
    container 'community.wave.seqera.io/library/minimap2_samtools:3a608f92b72cacce'

    input:
    tuple path(target), path(fai)
    path reads

    output:
    tuple path('reads.bam'), path('reads.bam.bai'), emit: bam
    path 'reads.meandepth.txt', emit: meandepth
    path 'reads.flagstat.txt', emit: flagstat

    script:
    """
    map_reads.sh ${target} ${reads} ${params.name} reads.bam ${task.cpus}
    """
}

process CLAIR3 {
    tag "${params.name}"
    container 'quay.io/biocontainers/clair3:2.0.3--py311hbc58adc_0'

    input:
    tuple path(target), path(fai)
    tuple path(bam), path(bai)
    path bed
    val gvcf                       // true: also write merge_output.gvcf.gz (reference blocks with GQ)

    output:
    tuple path('clair3/pileup.vcf.gz'), path('clair3/pileup.vcf.gz.tbi'), emit: pileup
    tuple path('clair3/merge_output.gvcf.gz'), path('clair3/merge_output.gvcf.gz.tbi'), emit: gvcf, optional: true

    script:
    def g = gvcf ? '--gvcf' : ''
    """
    run_clair3.sh --bam_fn=${bam} --ref_fn=${target} --threads=${task.cpus} --platform=ont \\
      --model_path=${params.clair3_model} --output=clair3 --bed_fn=${bed} --min_coverage=4 \\
      --sample_name=${params.name} ${g}
    """
}

process SNV_FILTER {
    tag "${params.name}"
    container 'quay.io/biocontainers/bcftools:1.24--h118bc1c_4'

    input:
    tuple path(pileup), path(tbi)

    output:
    tuple path('snvs.vcf.gz'), path('snvs.vcf.gz.tbi')

    script:
    """
    bcftools view -f PASS -v snps -m2 -M2 -e 'QUAL<${params.min_snv_qual}' ${pileup} -Oz -o snvs.vcf.gz
    bcftools index -t snvs.vcf.gz
    """
}
