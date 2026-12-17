// Side run to archive/main_markers.nf: the analysis of Hellberg et al. 2016 (J. Biogeogr. 43:2147) with the target added.
// Their five single-copy nuclear markers (ATPsb, An1, MM32, MM100, MM271) and only their GenBank sequences;
// alignment with PRANK, ML gene trees (RAxML-NG) rooted on P. lichen + P. randalli, POFAD distances between
// individuals (both alleles of each, simple indel coding) and their NeighborNet: does the target sit apart
// from the clusters of the named species? The reference, locus and allele steps are those of archive/main_markers.nf.
//
//   cd hellberg && nextflow run ../main.nf -params-file params_Porites_sp_v1_2.yaml
//
// Not reproduced: P. hawaiiensis (outgroup in the paper, not in GenBank), MrBayes trees, IMa2 (needs a
// population sample of each lineage; the target is one individual).

nextflow.enable.dsl = 2

include { TARGET_FASTA } from './modules/inputs.nf'
include { MARKER_REFERENCES } from './subworkflows/marker_references.nf'
include { LOCATE_LOCI } from './subworkflows/locate_loci.nf'
include { TARGET_ALLELES } from './subworkflows/target_alleles.nf'
include { TREE_SUMMARY } from './modules/phylo.nf'
include { HELLBERG_SET; PRANK; RAXML_NG; POFAD; PLOT_NETWORK; PLOT_HELLBERG_TREES } from './modules/hellberg.nf'

workflow {
    main:
    if (!(params.name ==~ /[A-Za-z0-9_]+/)) error "name must match [A-Za-z0-9_]+"
    ['fasta', 'reads', 'outdir'].each { p -> if (!params[p]) error "--${p} is required" }

    def loci_tsv = file(params.loci, checkIfExists: true)
    def mito     = params.mito ? file(params.mito, checkIfExists: true) : file("${projectDir}/assets/NO_MITO")
    def gff      = params.gff ? file(params.gff, checkIfExists: true) : file("${projectDir}/assets/NO_GFF")
    def dryad    = file("${projectDir}/assets/NO_DRYAD")

    // 00: target = assembly + mitogenome
    TARGET_FASTA(file(params.fasta, checkIfExists: true), mito)
    def target = TARGET_FASTA.out

    // 01: Hellberg et al. 2016 GenBank sequences
    def sources = channel.fromPath(params.genbank_sources, checkIfExists: true)
        .splitCsv(header: true, sep: '\t').map { r -> [r.source, r.term] }
    MARKER_REFERENCES(sources, file(params.genbank_rules, checkIfExists: true), loci_tsv, dryad,
        file(params.dryad_files, checkIfExists: true), file(params.dryad_species, checkIfExists: true))
    def meta = MARKER_REFERENCES.out.meta

    // 02: loci in the target (primer check includes MM271f2 / MM271R)
    LOCATE_LOCI(target, MARKER_REFERENCES.out.fasta, gff, file(params.primers, checkIfExists: true))

    // 03: the target's alleles (ONT reads)
    TARGET_ALLELES(target, file(params.reads, checkIfExists: true),
        LOCATE_LOCI.out.bed.map { _l, f -> f }.collect(), loci_tsv)

    // 04: alignments
    HELLBERG_SET(MARKER_REFERENCES.out.fasta.join(TARGET_ALLELES.out.fasta), meta)
    PRANK(HELLBERG_SET.out.fasta)

    // 05: gene trees, and where the target falls in each
    RAXML_NG(PRANK.out.join(HELLBERG_SET.out.outgroup))
    TREE_SUMMARY(RAXML_NG.out.tree.join(PRANK.out), meta)

    // 06: POFAD network, all loci and, as a check, without hellberg_check_without (MM271: the target's copy may
    // be a haplotype assembled twice)
    def drop = params.hellberg_check_without ? params.hellberg_check_without.tokenize(',') : []
    def pofad_sets = PRANK.out.map { _l, f -> f }.collect().map { fs -> ['all_loci', fs] }
    if (drop) {
        pofad_sets = pofad_sets.mix(PRANK.out.filter { l, _f -> !(l in drop) }.map { _l, f -> f }.collect()
            .map { fs -> ["without_${drop.join('_')}", fs] })
    }
    POFAD(pofad_sets, meta)
    PLOT_NETWORK(POFAD.out.matrix)

    // 07: plots of the gene trees
    PLOT_HELLBERG_TREES(RAXML_NG.out.tree.map { _l, f -> f }.collect(), meta)

    publish:
    inputs     = channel.value(groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params)))
                     .collectFile(name: 'params.json')
    references = MARKER_REFERENCES.out.fasta.map { _l, f -> f }.mix(MARKER_REFERENCES.out.meta)
    genbank    = MARKER_REFERENCES.out.gb
    loci_found = LOCATE_LOCI.out.table.mix(LOCATE_LOCI.out.regions, LOCATE_LOCI.out.bed.map { _l, f -> f })
    blast      = LOCATE_LOCI.out.blast
    alleles    = TARGET_ALLELES.out.table.mix(TARGET_ALLELES.out.fasta.map { _l, f -> f }, TARGET_ALLELES.out.phased,
                     TARGET_ALLELES.out.meandepth, TARGET_ALLELES.out.flagstat)
    alignments = HELLBERG_SET.out.fasta.mix(PRANK.out).map { _l, f -> f }
    gene_trees = RAXML_NG.out.files.mix(TREE_SUMMARY.out.placement, TREE_SUMMARY.out.distances)
    pofad      = POFAD.out.files.flatten()
    networks   = PLOT_NETWORK.out.flatten()
    plots      = PLOT_HELLBERG_TREES.out.flatten()
}

// ---------------------------------------------------------------- published results
// Paths are relative to outputDir (params.outdir, nextflow.config). Files are copied.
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
