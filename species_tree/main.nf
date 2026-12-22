// Species trees of Porites from single-copy BUSCO proteins.
//   nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml

nextflow.enable.dsl = 2

include { NCBI_DOWNLOAD } from './modules/00_ncbi_download.nf'
include { BUSCO } from './modules/01_busco.nf'
include { SHARED_LOCI } from './modules/02_loci.nf'
include { ALIGN_TRIM } from './modules/03_alignments.nf'
include { CONCAT_TREE } from './modules/04_concat.nf'
include { GENE_TREES } from './modules/05_gene_trees.nf'
include { ASTRAL } from './modules/06_astral.nf'
include { PLOT } from './modules/07_plots.nf'

// Stops with a message if genomes.tsv or the outgroup is not valid.
def check_genomes(rows, outgroup) {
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

    def names      = rows.collect { r -> r.name }
    def duplicates = names.findAll { n -> names.count(n) > 1 }.unique()
    if (duplicates) {
        error "genomes.tsv: names used twice: ${duplicates.join(', ')}"
    }

    // an empty --outgroup arrives as true, not as text
    if (!(outgroup instanceof CharSequence) || !outgroup) {
        error "outgroup not set: give the name in genomes.tsv to root the trees on (params file or set via --outgroup NAME)"
    }
    if (!(outgroup in names)) {
        error "outgroup ${outgroup} is not a name in genomes.tsv"
    }
    ['small', 'large'].each { set ->
        if (!rows.find { r -> r.name == outgroup && r[set] == 'yes' }) {
            error "outgroup ${outgroup} is not in the ${set} set of genomes.tsv"
        }
    }
}

workflow {
    main:
    def genomes_tsv = file(params.genomes, checkIfExists: true)
    def rows        = genomes_tsv.splitCsv(header: true, sep: '\t')
    check_genomes(rows, params.outgroup)

    // [name, fasta]: downloaded by accession, or a path relative to genomes.tsv
    def accessions = channel.fromList(rows.findAll { r -> r.accession })
        .map { r -> [r.name, r.accession] }
    def local_fastas = channel.fromList(rows.findAll { r -> r.fasta })
        .map { r -> [r.name, file(genomes_tsv.parent.resolve(r.fasta).normalize().toString(), checkIfExists: true)] }
    NCBI_DOWNLOAD(accessions)
    BUSCO(NCBI_DOWNLOAD.out.mix(local_fastas))

    // [set, names, busco folders]
    def membership = channel.fromList(rows.collectMany { r ->
        ['small', 'large'].findAll { set -> r[set] == 'yes' }.collect { set -> [r.name, set] }
    })
    def sets = BUSCO.out
        .combine(membership, by: 0)
        .map { name, busco, set -> [set, name, busco] }
        .groupTuple()

    SHARED_LOCI(sets)
    ALIGN_TRIM(SHARED_LOCI.out.loci)
    CONCAT_TREE(ALIGN_TRIM.out)
    GENE_TREES(ALIGN_TRIM.out)
    ASTRAL(GENE_TREES.out.trees)
    PLOT(ASTRAL.out.tree.join(CONCAT_TREE.out.tree))

    def params_text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params))
    def params_json = channel.value(params_text).collectFile(name: 'params.json')

    publish:
    inputs      = channel.fromPath(params.genomes).collectFile(name: 'genomes.tsv').mix(params_json)
    busco       = BUSCO.out
    loci        = SHARED_LOCI.out.genes
    alignments  = ALIGN_TRIM.out
    concat      = CONCAT_TREE.out.files
    gene_trees  = GENE_TREES.out.trees.join(GENE_TREES.out.files)
    astral      = ASTRAL.out.tree.join(ASTRAL.out.log)
    plots       = PLOT.out
}

// Folder of each output in the results folder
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
