// The new Porites genome against other annotated genomes, all annotated the same way.
//   nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml

nextflow.enable.dsl = 2

include { NCBI_DOWNLOAD } from './modules/ncbi_download.nf'
include { ANNOTATE_REF } from './subworkflows/annotate_ref.nf'
include { COMPARE } from './subworkflows/compare.nf'

// Stops with a message if the genome list is not valid.
def check_genomes(genomes, extra_gbks) {
    genomes.each { g ->
        if (!g.name || !(g.name.toString() ==~ /[A-Za-z0-9_]+/)) {
            error "each genome needs a `name` of letters, digits and '_', got: ${g}"
        }
        if (!g.accession && !(g.fasta && g.gff)) {
            error "genome ${g.name}: give either `accession` or both `fasta` and `gff`"
        }
    }
    def names      = genomes.collect { g -> g.name }
    def duplicates = names.findAll { n -> names.count(n) > 1 }.unique()
    if (duplicates) {
        error "genome names used twice: ${duplicates.join(', ')}"
    }
    def n_genomes = genomes.size() + extra_gbks.size()
    if (n_genomes < 2) {
        error "funannotate compare needs at least two genomes (genomes and compare_gbks), got ${n_genomes}"
    }
}

workflow {
    main:
    def genomes    = (params.genomes ?: []) as List
    def extra_gbks = (params.compare_gbks ?: []) as List
    check_genomes(genomes, extra_gbks)

    def funannotate_db = channel.value(file(params.funannotate_db, checkIfExists: true))
    def eggnog_db      = channel.value(file(params.eggnog_db, checkIfExists: true))

    // genomes given as files or downloaded by accession: [name, fasta, gff]
    def local_genomes = channel.fromList(genomes.findAll { g -> g.fasta && g.gff })
        .map { g -> tuple(g.name.toString(), file(g.fasta, checkIfExists: true), file(g.gff, checkIfExists: true)) }
    def accessions = channel.fromList(genomes.findAll { g -> !(g.fasta && g.gff) })
        .map { g -> tuple(g.name.toString(), g.accession.toString()) }
    NCBI_DOWNLOAD(accessions)

    ANNOTATE_REF(local_genomes.mix(NCBI_DOWNLOAD.out.genome), funannotate_db, eggnog_db)

    def gbks = ANNOTATE_REF.out.gbk
        .map { _sp, gbk -> gbk }
        .mix(channel.fromList(extra_gbks).map { p -> file(p, checkIfExists: true) })
    COMPARE(gbks, funannotate_db)

    def params_text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params))
    def params_json = channel.value(params_text).collectFile(name: 'params.json')

    publish:
    inputs     = params_json
    ncbi       = NCBI_DOWNLOAD.out.genome
    prepared   = ANNOTATE_REF.out.prepared
    seqmap     = ANNOTATE_REF.out.seqmap.mix(ANNOTATE_REF.out.prep_summary)
    proteins   = ANNOTATE_REF.out.proteins
    eggnog     = ANNOTATE_REF.out.eggnog
    iprscan    = ANNOTATE_REF.out.iprscan
    phobius    = ANNOTATE_REF.out.phobius
    annotation = ANNOTATE_REF.out.annotate_dir
    stats      = ANNOTATE_REF.out.stats_json
    compare    = COMPARE.out.compare_dir.flatten()
}

// Folder of each output in the results folder
output {
    inputs     { path '00_inputs' }
    ncbi       { path '00_inputs/ncbi' }
    prepared   { path { sp, _files -> "01_prepared/${sp}" } }
    seqmap     { path '01_prepared' }
    proteins   { path { sp, _files -> "02_proteins/${sp}" } }
    eggnog     { path { sp, _files -> "03_functional_annotation/${sp}/eggnog" } }
    iprscan    { path { sp, _files -> "03_functional_annotation/${sp}/interproscan" } }
    phobius    { path { sp, _files -> "03_functional_annotation/${sp}/phobius" } }
    annotation { path { sp, _files -> "03_functional_annotation/${sp}/funannotate" } }
    stats      { path { sp, _files -> "03_functional_annotation/${sp}/funannotate" } }
    compare    { path '04_compare' }
}
