// BUSCO single-copy phylogeny of the new Porites assembly, two taxon sets (small, large) x
// two approaches (concatenated ML, ASTRAL-IV) = 4 trees, plus the quartet and tanglegram plots.
//
//   nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml
// genomes.tsv lists every genome (the new one and the references): name (tip label), an NCBI accession
// (downloaded) or a fasta, and its taxon sets (small, large). BUSCO runs on every genome.
//
// Steps as in the earlier runs (earlier single_ref and astral_expanded runs, see archive/), except
// ASTRAL-IV is run unconstrained (the earlier runs passed the concatenated tree with -c, which in
// ASTRAL-IV is a topology constraint).

// Processes: modules/ (one file per results step); their scripts: bin/. Tools: one pinned container per process
// (Apptainer); -profile conda uses the same versions as conda packages.

nextflow.enable.dsl = 2

include { NCBI_DOWNLOAD } from './modules/00_ncbi_download.nf'
include { BUSCO } from './modules/01_busco.nf'
include { SHARED_LOCI } from './modules/02_loci.nf'
include { ALIGN_TRIM } from './modules/03_alignments.nf'
include { CONCAT_TREE } from './modules/04_concat.nf'
include { GENE_TREES } from './modules/05_gene_trees.nf'
include { ASTRAL } from './modules/06_astral.nf'
include { PLOT } from './modules/07_plots.nf'

workflow {

    main:
        // ---- genomes.tsv: name, accession, fasta, small, large; checked before anything starts
        def tsv  = file(params.genomes, checkIfExists: true)
        def rows = tsv.splitCsv(header: true, sep: '\t')
        def names = rows.collect { r -> r.name }
        rows.each { r ->
            if (!(r.name ==~ /[A-Za-z0-9_.]+/)) {
                error "genomes.tsv: name of letters, digits, '_' and '.' needed (the tip label), got: '${r.name}'"
            }
            if (!r.accession == !r.fasta) {
                error "genomes.tsv: ${r.name}: give either an accession or a fasta"
            }
            if (!(r.small in ['yes', 'no'] && r.large in ['yes', 'no'])) {
                error "genomes.tsv: ${r.name}: small and large must be yes or no"
            }
        }
        def dup = names.findAll { n -> names.count(n) > 1 }.unique()
        if (dup) {
            error "genomes.tsv: names used twice: ${dup.join(', ')}"
        }
        // a bare --outgroup or --outgroup '' arrives as true, not as text
        if (!(params.outgroup instanceof CharSequence) || !params.outgroup) {
            error "outgroup not set: give the name in genomes.tsv to root the trees on (params file or set via --outgroup NAME)"
        }
        if (!(params.outgroup in names)) {
            error "outgroup ${params.outgroup} is not a name in genomes.tsv"
        }
        ['small', 'large'].each { set ->
            if (!rows.find { r -> r.name == params.outgroup && r[set] == 'yes' }) {
                error "outgroup ${params.outgroup} is not in the ${set} set of genomes.tsv"
            }
        }

        // ---- FASTA of every genome: downloaded by accession, or given (path relative to the folder of genomes.tsv)
        NCBI_DOWNLOAD(channel.fromList(rows.findAll { r -> r.accession }).map { r -> [r.name, r.accession] })
        def fastas = NCBI_DOWNLOAD.out.mix(channel.fromList(rows.findAll { r -> r.fasta })
            .map { r -> [r.name, file(tsv.parent.resolve(r.fasta).normalize().toString(), checkIfExists: true)] })

        // ---- BUSCO on every genome, then each run into the taxon sets it belongs to
        BUSCO(fastas)
        def membership = channel.fromList(rows.collectMany { r ->
            ['small', 'large'].findAll { set -> r[set] == 'yes' }.collect { set -> [r.name, set] } })
        def sets = BUSCO.out.combine(membership, by: 0)
            .map { name, busco, set -> [set, name, busco] }
            .groupTuple()

        SHARED_LOCI(sets)
        ALIGN_TRIM(SHARED_LOCI.out.loci)
        CONCAT_TREE(ALIGN_TRIM.out)
        GENE_TREES(ALIGN_TRIM.out)
        ASTRAL(GENE_TREES.out.trees)
        PLOT(ASTRAL.out.tree.join(CONCAT_TREE.out.tree))

    // what is published, by output name; where each output goes: the output block below
    publish:
    inputs      = channel.fromPath(params.genomes).collectFile(name: 'genomes.tsv')   // a copy: files outside work/ are not published
                      .mix(channel.value(groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params)))
                               .collectFile(name: 'params.json'))
    busco       = BUSCO.out
    loci        = SHARED_LOCI.out.genes
    alignments  = ALIGN_TRIM.out
    concat      = CONCAT_TREE.out.files
    gene_trees  = GENE_TREES.out.trees.join(GENE_TREES.out.files)
    astral      = ASTRAL.out.tree.join(ASTRAL.out.log)
    plots       = PLOT.out
}

// ---------------------------------------------------------------- published results
// One entry per output of the publish: section above. Paths are relative to outputDir
// (params.outdir, nextflow.config); a closure gets one channel value and returns its folder.
// Change a folder here, nowhere else. Files are copied (workflow.output.mode).
output {
    inputs      { path '00_inputs' }
    busco       { path '01_busco' }
    loci        { path { taxa, _files -> "02_loci/${taxa}" } }
    alignments  { path { taxa, _files -> "03_alignments/${taxa}" } }
    concat      { path { taxa, _f1, _f2, _f3 -> "04_concat/${taxa}" } }
    gene_trees  { path { taxa, _f1, _f2 -> "05_gene_trees/${taxa}" } }
    astral      { path { taxa, _f1, _f2 -> "06_astral/${taxa}" } }
    plots       { path { taxa, _files -> "07_plots/${taxa}" } }
}
