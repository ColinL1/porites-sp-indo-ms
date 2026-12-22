// Region, copies, primer fit and gene models of every locus in the target.

include { MAKEBLASTDB; BLAST_LOCUS; LOCATE_LOCUS } from '../modules/locate.nf'

workflow LOCATE_LOCI {
    take:
    target         // value: [target.fa, .fai]
    refs           // [locus, refs.fa]
    gff
    primers

    main:
    MAKEBLASTDB(target)
    BLAST_LOCUS(refs, MAKEBLASTDB.out)
    LOCATE_LOCUS(BLAST_LOCUS.out, target, gff, primers)

    emit:
    bed     = LOCATE_LOCUS.out.bed          // [locus, <locus>.bed]
    table   = LOCATE_LOCUS.out.table
    regions = LOCATE_LOCUS.out.regions
    blast   = BLAST_LOCUS.out.map { _l, f -> f }
}
