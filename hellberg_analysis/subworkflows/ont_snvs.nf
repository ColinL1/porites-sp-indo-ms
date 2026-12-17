// subworkflows/ont_snvs.nf -- ONT reads of the target mapped to its own assembly, SNVs called with Clair3
// in the given regions (optionally with a gVCF: reference blocks with genotype quality), PASS SNVs kept.
// params.clair3_dir: a finished Clair3 output folder (pileup.vcf.gz, merge_output.gvcf.gz + .tbi) used instead
// of running Clair3 again.

include { MAP_READS; CLAIR3; SNV_FILTER } from '../modules/ont.nf'

workflow ONT_SNVS {
    take:
    target         // value: [target.fa, .fai]
    reads
    bed            // regions to call
    gvcf           // value: true / false

    main:
    MAP_READS(target, reads)
    def pileup_ch
    def gvcf_ch
    if (params.clair3_dir) {
        def d = params.clair3_dir
        pileup_ch = channel.value([file("${d}/pileup.vcf.gz", checkIfExists: true), file("${d}/pileup.vcf.gz.tbi", checkIfExists: true)])
        gvcf_ch   = gvcf ? channel.value([file("${d}/merge_output.gvcf.gz", checkIfExists: true), file("${d}/merge_output.gvcf.gz.tbi", checkIfExists: true)]) : channel.empty()
    } else {
        CLAIR3(target, MAP_READS.out.bam, bed, gvcf)
        pileup_ch = CLAIR3.out.pileup
        gvcf_ch   = CLAIR3.out.gvcf
    }
    SNV_FILTER(pileup_ch)

    emit:
    bam       = MAP_READS.out.bam
    pileup    = pileup_ch
    gvcf      = gvcf_ch
    snvs      = SNV_FILTER.out
    meandepth = MAP_READS.out.meandepth
    flagstat  = MAP_READS.out.flagstat
}
