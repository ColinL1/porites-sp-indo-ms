// subworkflows/target_alleles.nf -- The target's sequences per locus: two phased alleles for nuclear loci
// (ONT SNVs around the loci, WhatsHap), the assembly sequence for mitochondrial and ITS loci.

include { CALL_REGIONS } from '../modules/locate.nf'
include { ONT_SNVS } from './ont_snvs.nf'
include { WHATSHAP_PHASE; LOCUS_ALLELES } from '../modules/alleles.nf'

workflow TARGET_ALLELES {
    take:
    target         // value: [target.fa, .fai]
    reads
    beds           // all <locus>.bed (collected)
    loci

    main:
    CALL_REGIONS(beds, target)
    ONT_SNVS(target, reads, CALL_REGIONS.out, false)
    WHATSHAP_PHASE(ONT_SNVS.out.snvs, target, ONT_SNVS.out.bam)
    LOCUS_ALLELES(beds, loci, target, WHATSHAP_PHASE.out)

    emit:
    fasta     = LOCUS_ALLELES.out.fasta.flatten().map { f -> [f.baseName - 'target_', f] }   // [locus, fa]
    table     = LOCUS_ALLELES.out.table
    phased    = WHATSHAP_PHASE.out
    meandepth = ONT_SNVS.out.meandepth
    flagstat  = ONT_SNVS.out.flagstat
}
