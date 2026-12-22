// Published sequences per locus, and a table with species, individual and allele.

include { FETCH_GENBANK; PARSE_REFERENCES } from '../modules/references.nf'

workflow MARKER_REFERENCES {
    take:
    sources        // [source, Entrez term]
    rules
    loci
    dryad_dir
    dryad_files
    dryad_species

    main:
    FETCH_GENBANK(sources)
    def gbs  = FETCH_GENBANK.out.map { _s, f -> f }.collect()
    def args = FETCH_GENBANK.out.map { s, f -> "${s}=gb/${f.name}" }.collect().map { l -> l.sort().join(' ') }
    PARSE_REFERENCES(gbs, args, rules, loci, dryad_dir, dryad_files, dryad_species)

    emit:
    fasta = PARSE_REFERENCES.out.fasta.flatten().map { f -> [f.baseName, f] }   // [locus, refs.fa]
    meta  = PARSE_REFERENCES.out.meta
    gb    = FETCH_GENBANK.out.map { _s, f -> f }
}
