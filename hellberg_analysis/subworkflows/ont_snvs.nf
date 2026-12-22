// SNVs of the target from its ONT reads. params.clair3_dir: a finished Clair3 folder to use instead.

include { MAP_READS; CLAIR3; SNV_FILTER } from '../modules/ont.nf'

// [VCF, index] in params.clair3_dir
def clair3_file(name) {
    ['', '.tbi'].collect { suffix -> file("${params.clair3_dir}/${name}${suffix}", checkIfExists: true) }
}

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
        pileup_ch = channel.value(clair3_file('pileup.vcf.gz'))
        gvcf_ch   = gvcf ? channel.value(clair3_file('merge_output.gvcf.gz')) : channel.empty()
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
