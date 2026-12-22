// The nuclear markers of Hellberg et al. 2016 (J. Biogeogr. 43:2147) with the target added: gene trees, POFAD
// distances between individuals and their NeighborNet.
//   cd hellberg && nextflow run ../main.nf -params-file params_Porites_sp_v1_2.yaml

nextflow.enable.dsl = 2

include { TARGET_FASTA } from './modules/inputs.nf'
include { MARKER_REFERENCES } from './subworkflows/marker_references.nf'
include { LOCATE_LOCI } from './subworkflows/locate_loci.nf'
include { TARGET_ALLELES } from './subworkflows/target_alleles.nf'
include { TREE_SUMMARY } from './modules/phylo.nf'
include { HELLBERG_SET; PRANK; RAXML_NG; POFAD; PLOT_NETWORK; PLOT_HELLBERG_TREES } from './modules/hellberg.nf'

// Stops with a message if a required parameter is missing.
def check_params() {
    if (!(params.name ==~ /[A-Za-z0-9_]+/)) {
        error "name must match [A-Za-z0-9_]+"
    }
    ['fasta', 'reads', 'outdir'].each { p ->
        if (!params[p]) error "--${p} is required"
    }
}

workflow {
    main:
    check_params()
    def loci_tsv = file(params.loci, checkIfExists: true)
    def mito     = file(params.mito ?: "${projectDir}/assets/NO_MITO", checkIfExists: true)
    def gff      = file(params.gff ?: "${projectDir}/assets/NO_GFF", checkIfExists: true)
    def dryad    = file("${projectDir}/assets/NO_DRYAD")

    // 00: assembly and mitogenome of the target
    TARGET_FASTA(file(params.fasta, checkIfExists: true), mito)
    def target = TARGET_FASTA.out

    // 01: published sequences
    def sources = channel.fromPath(params.genbank_sources, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .map { r -> [r.source, r.term] }
    MARKER_REFERENCES(sources, file(params.genbank_rules, checkIfExists: true), loci_tsv, dryad,
        file(params.dryad_files, checkIfExists: true), file(params.dryad_species, checkIfExists: true))
    def meta = MARKER_REFERENCES.out.meta

    // 02: loci in the target
    LOCATE_LOCI(target, MARKER_REFERENCES.out.fasta, gff, file(params.primers, checkIfExists: true))
    def beds = LOCATE_LOCI.out.bed.map { _l, f -> f }

    // 03: alleles of the target
    TARGET_ALLELES(target, file(params.reads, checkIfExists: true), beds.collect(), loci_tsv)

    // 04: alignments
    HELLBERG_SET(MARKER_REFERENCES.out.fasta.join(TARGET_ALLELES.out.fasta), meta)
    PRANK(HELLBERG_SET.out.fasta)

    // 05: gene trees
    RAXML_NG(PRANK.out.join(HELLBERG_SET.out.outgroup))
    TREE_SUMMARY(RAXML_NG.out.tree.join(PRANK.out), meta)

    // 06: POFAD distances and networks, with all loci and without hellberg_check_without
    def left_out   = params.hellberg_check_without ? params.hellberg_check_without.tokenize(',') : []
    def pofad_sets = PRANK.out.map { _l, f -> f }.collect().map { alns -> ['all_loci', alns] }
    if (left_out) {
        def reduced_set = PRANK.out.filter { l, _f -> !(l in left_out) }
            .map { _l, f -> f }
            .collect()
            .map { alns -> ["without_${left_out.join('_')}", alns] }
        pofad_sets = pofad_sets.mix(reduced_set)
    }
    POFAD(pofad_sets, meta)
    PLOT_NETWORK(POFAD.out.matrix)

    // 07: plots of the gene trees
    PLOT_HELLBERG_TREES(RAXML_NG.out.tree.map { _l, f -> f }.collect(), meta)

    def params_text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params))
    def params_json = channel.value(params_text).collectFile(name: 'params.json')

    publish:
    inputs     = params_json
    references = MARKER_REFERENCES.out.fasta.map { _l, f -> f }.mix(MARKER_REFERENCES.out.meta)
    genbank    = MARKER_REFERENCES.out.gb
    loci_found = LOCATE_LOCI.out.table.mix(LOCATE_LOCI.out.regions, beds)
    blast      = LOCATE_LOCI.out.blast
    alleles    = TARGET_ALLELES.out.table.mix(TARGET_ALLELES.out.fasta.map { _l, f -> f }, TARGET_ALLELES.out.phased,
                     TARGET_ALLELES.out.meandepth, TARGET_ALLELES.out.flagstat)
    alignments = HELLBERG_SET.out.fasta.mix(PRANK.out).map { _l, f -> f }
    gene_trees = RAXML_NG.out.files.mix(TREE_SUMMARY.out.placement, TREE_SUMMARY.out.distances)
    pofad      = POFAD.out.files.flatten()
    networks   = PLOT_NETWORK.out.flatten()
    plots      = PLOT_HELLBERG_TREES.out.flatten()
}

// Folder of each output in the results folder
output {
    inputs     { path '00_inputs' }
    references { path '01_references' }
    genbank    { path '01_references/genbank' }
    loci_found { path '02_loci' }
    blast      { path '02_loci/blast' }
    alleles    { path '03_target_alleles' }
    alignments { path '04_alignments' }
    gene_trees { path '05_gene_trees' }
    pofad      { path { f -> "06_pofad/${f.parent.name}" } }
    networks   { path { f -> "07_plots/${f.parent.name}" } }
    plots      { path '07_plots' }
}
