// Tests of hybridization and introgression of one target genome against a panel of references.
//   nextflow run main.nf -params-file params/Porites_sp_v1_2.yaml

nextflow.enable.dsl = 2

include { INPUTS } from './modules/00_inputs.nf'
include { NCBI_DOWNLOAD } from './modules/00_ncbi_download.nf'
include { MAP_READS; CLAIR3; SNV_FILTER; MOSDEPTH } from './modules/01_heterozygosity.nf'
include { SPLIT_SNVS; PHASE_SCAFFOLD; PHASE_CONCAT; PHASE_STATS_HAPLOTAG } from './modules/02_phasing.nf'
include { ALIGN_REFERENCE } from './modules/03_reference_alignment.nf'
include { ANCESTRY_PAINTING } from './modules/04_ancestry_painting.nf'
include { JOINT_VCF } from './modules/joint_vcf.nf'
include { DSUITE } from './modules/05_d_statistics.nf'
include { GENO; TWISST; TWISST_PLOT } from './modules/06_twisst.nf'
include { ROBUSTNESS_TREES; TWISST_CELL; ROBUSTNESS_SUMMARY } from './modules/07_twisst_robustness.nf'
include { HYDE } from './modules/08_hyde.nf'
include { PCA; PLINK_BED; ADMIXTURE; ADMIXTURE_CV } from './modules/09_pca_admixture.nf'
include { MITO_READS; MITO_SUBSAMPLE; MITO_FLYE } from './modules/10_mitogenome.nf'
include { MITO_SEQUENCES; MITO_ALIGN; MITO_TREE; MITO_SUMMARY } from './modules/10_mitogenome.nf'
include { SUMMARY } from './modules/summary.nf'

// Stops with a message if a required parameter is missing or references.tsv is not valid.
def check_inputs(rows) {
    if (!(params.name ==~ /[A-Za-z0-9_]+/)) {
        error "name must match [A-Za-z0-9_]+"
    }
    ['fasta', 'reads', 'references'].each { p ->
        if (!params[p]) error "--${p} is required"
    }

    def roles = ['parent1', 'parent2', 'outgroup', 'extra']
    rows.each { r ->
        if (!(r.name ==~ /[A-Za-z0-9_]+/)) {
            error "references.tsv: name must match [A-Za-z0-9_]+, got: '${r.name}'"
        }
        if (!r.accession == !r.fasta) {
            error "references.tsv: ${r.name}: give either an accession or a fasta"
        }
        if (!(r.role in roles)) {
            error "references.tsv: ${r.name}: role '${r.role}' not in ${roles.join(', ')}"
        }
    }
    def names      = rows.collect { r -> r.name }
    def duplicates = names.findAll { n -> names.count(n) > 1 }.unique()
    if (duplicates) {
        error "references.tsv: names used twice: ${duplicates.join(', ')}"
    }
    ['parent1', 'parent2'].each { role ->
        if (names_with_role(rows, role).size() != 1) error "references.tsv: need exactly one ${role}"
    }

    def outgroups = names_with_role(rows, 'outgroup')
    if (!outgroups) {
        error "references.tsv: need at least one outgroup"
    }
    if (params.robustness_outgroup && !(params.robustness_outgroup in outgroups)) {
        error "robustness_outgroup ${params.robustness_outgroup} is not an outgroup in references.tsv"
    }
}

def names_with_role(rows, role) {
    rows.findAll { r -> r.role == role }.collect { r -> r.name }
}

// File given in references.tsv, relative to the folder of that table
def reference_file(table, path) {
    file(table.parent.resolve(path).normalize().toString(), checkIfExists: true)
}

// Text of references.tsv for the scripts, with the FASTA paths as staged by MITO_SEQUENCES (ref/ and mito/)
def staged_references(table, rows, fastas) {
    def fasta_names = fastas.collectEntries { name, fasta -> [name, fasta.name] }
    def lines = rows.collect { r ->
        def mito = r.mito ? "mito/${reference_file(table, r.mito).name}" : ''
        [r.name, "ref/${fasta_names[r.name]}", r.preset, r.role, r.species, mito].join('\t')
    }
    (["name\tfasta\tpreset\trole\tspecies\tmito"] + lines).join('\n') + '\n'
}

workflow {
    main:
    def refs_tsv = file(params.references, checkIfExists: true)
    def rows     = refs_tsv.splitCsv(header: true, sep: '\t')
    check_inputs(rows)

    // target
    def reads     = file(params.reads, checkIfExists: true)
    def bait      = file(params.mito_bait, checkIfExists: true)
    def scaffolds = file(params.scaffolds ?: "${projectDir}/assets/NO_SCAFFOLDS", checkIfExists: true)
    def agp       = file(params.agp ?: "${projectDir}/assets/NO_AGP", checkIfExists: true)
    INPUTS(file(params.fasta, checkIfExists: true), scaffolds)
    def target = INPUTS.out.target.first()
    def bed    = INPUTS.out.bed.first()

    // references: [name, fasta], downloaded by accession or given
    def accessions = channel.fromList(rows.findAll { r -> r.accession })
        .map { r -> [r.name, r.accession] }
    def local_fastas = channel.fromList(rows.findAll { r -> r.fasta })
        .map { r -> [r.name, reference_file(refs_tsv, r.fasta)] }
    NCBI_DOWNLOAD(accessions)
    def ref_fastas = NCBI_DOWNLOAD.out.mix(local_fastas)
    def ref_mitos  = rows.findAll { r -> r.mito }.collect { r -> reference_file(refs_tsv, r.mito) }
    def references = ref_fastas.toList()
        .map { fastas -> staged_references(refs_tsv, rows, fastas) }
        .collectFile(name: 'references.tsv')

    def outgroups = channel.fromList(names_with_role(rows, 'outgroup'))
    def parents   = channel.value(names_with_role(rows, 'parent1') + names_with_role(rows, 'parent2'))
    def quartets  = outgroups.combine(parents)   // [outgroup, parent1, parent2]

    // 01: SNVs of the target
    MAP_READS(target, reads)
    def bam = MAP_READS.out.bam.first()
    CLAIR3(target, bam, bed)
    def pileup = CLAIR3.out.first()
    SNV_FILTER(pileup, bed, MAP_READS.out.meandepth)
    MOSDEPTH(bam)

    // 02: phasing
    SPLIT_SNVS(SNV_FILTER.out.snvs, bed)
    def scaffold_snvs = SPLIT_SNVS.out.flatten().map { f -> [f.name - '.in.vcf.gz', f] }
    PHASE_SCAFFOLD(scaffold_snvs, target, bam)
    PHASE_CONCAT(PHASE_SCAFFOLD.out.collect(), bed)
    PHASE_STATS_HAPLOTAG(PHASE_CONCAT.out, target, bam)

    // 03: references aligned to the target
    def preset = rows.collectEntries { r -> [r.name, r.preset] }
    ALIGN_REFERENCE(ref_fastas.map { name, fasta -> [name, fasta, preset[name]] }, target)
    def alignments = ALIGN_REFERENCE.out.files.flatten().collect()
    def alignment_table = ALIGN_REFERENCE.out.stats.collectFile(name: 'alignment_stats.tsv',
        seed: "name\tpreset\tvariants\tcallable_bp\n", sort: { f -> f.name })

    // 04: ancestry painting
    ANCESTRY_PAINTING(references, alignments, target, PHASE_STATS_HAPLOTAG.out.bam)

    // genotypes of the parents, target and outgroups (quartet), and of all genomes (panel)
    JOINT_VCF(channel.of('quartet', 'panel'), references, alignments, pileup, target)
    def quartet_vcf = JOINT_VCF.out.filter { set, _vcf, _tbi -> set == 'quartet' }.first()
    def panel_vcf   = JOINT_VCF.out.filter { set, _vcf, _tbi -> set == 'panel' }.first()

    // 05: D-statistics
    DSUITE(quartets.combine(quartet_vcf).map { og, p1, p2, _set, vcf, tbi -> [og, p1, p2, vcf, tbi] })

    // 06: Twisst
    GENO(quartet_vcf)
    def geno = GENO.out.first()
    TWISST(quartets.combine(geno).combine(references))
    TWISST_PLOT(TWISST.out.weights.flatten().collect(), references, target)

    // 07: Twisst robustness, for one outgroup
    def grid_outgroup = params.robustness_outgroup ? channel.value(params.robustness_outgroup) : outgroups.first()
    ROBUSTNESS_TREES(geno, PHASE_CONCAT.out.first(), PHASE_STATS_HAPLOTAG.out.blocks, references, grid_outgroup)
    def cells = ROBUSTNESS_TREES.out.trees.flatten()
        .map { f -> [f.name - '_trees.nwk', f] }
        .combine(parents)
        .combine(grid_outgroup)
    TWISST_CELL(cells, ROBUSTNESS_TREES.out.meta.first())
    ROBUSTNESS_SUMMARY(TWISST_CELL.out.weights.flatten().collect(), MOSDEPTH.out.regions, alignments, references, agp)

    // 08: HyDe
    HYDE(panel_vcf, references)

    // 09: PCA and ADMIXTURE
    PCA(panel_vcf, references)
    PLINK_BED(PCA.out.vcf)
    ADMIXTURE(PLINK_BED.out.combine(channel.of(2, 3, 4, 5)))
    ADMIXTURE_CV(ADMIXTURE.out.log.collect(), PLINK_BED.out)

    // 10: mitogenome
    def target_mito
    def mito_source
    def flye_info = channel.empty()
    if (params.mito) {
        target_mito = channel.value(file(params.mito, checkIfExists: true))
        mito_source = 'given'
    } else {
        MITO_READS(bait, reads)
        MITO_SUBSAMPLE(MITO_READS.out)
        MITO_FLYE(MITO_SUBSAMPLE.out)
        target_mito = MITO_FLYE.out.fasta
        flye_info   = MITO_FLYE.out.info
        mito_source = 'assembled from reads (Flye)'
    }
    MITO_SEQUENCES(target_mito, mito_source, bait, references, ref_fastas.map { _n, f -> f }.collect(), ref_mitos)
    MITO_ALIGN(MITO_SEQUENCES.out.fasta)
    MITO_TREE(MITO_ALIGN.out.aln)
    MITO_SUMMARY(MITO_TREE.out.tree)

    SUMMARY(
        SNV_FILTER.out.het,
        PHASE_STATS_HAPLOTAG.out.stats,
        ANCESTRY_PAINTING.out.summary,
        DSUITE.out.collect(),
        TWISST_PLOT.out.summary,
        ROBUSTNESS_SUMMARY.out.summary.mix(ROBUSTNESS_SUMMARY.out.context).collect(),
        HYDE.out.summary,
        PCA.out.distances.mix(ADMIXTURE_CV.out.cv).collect(),
        MITO_SEQUENCES.out.sources.mix(MITO_SUMMARY.out).collect(),
        references)

    // copies of the inputs in the results
    def refs_copy   = channel.fromPath(refs_tsv).collectFile(name: 'references.tsv')
    def params_text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(params))
    def params_json = channel.value(params_text).collectFile(name: 'params.json')

    publish:
    inputs              = INPUTS.out.bed.mix(refs_copy, params_json)
    heterozygosity      = SNV_FILTER.out.het.mix(SNV_FILTER.out.snvs, MAP_READS.out.flagstat, MAP_READS.out.meandepth)
    depth               = MOSDEPTH.out.files
    phasing             = PHASE_CONCAT.out.mix(PHASE_STATS_HAPLOTAG.out.summary, PHASE_STATS_HAPLOTAG.out.stats,
                              PHASE_STATS_HAPLOTAG.out.blocks)
    alignment_stats     = alignment_table
    reference_alignment = ALIGN_REFERENCE.out.by_name
    ancestry_painting   = ANCESTRY_PAINTING.out.summary.mix(ANCESTRY_PAINTING.out.files)
    d_statistics        = DSUITE.out
    twisst              = TWISST_PLOT.out.summary.mix(TWISST_PLOT.out.plots)
    twisst_outgroup     = TWISST.out.by_outgroup
    robustness          = ROBUSTNESS_SUMMARY.out.summary.mix(ROBUSTNESS_SUMMARY.out.context,
                              ROBUSTNESS_SUMMARY.out.context_windows)
    robustness_grid     = ROBUSTNESS_TREES.out.trees.mix(ROBUSTNESS_TREES.out.meta).flatten()
    robustness_cell     = TWISST_CELL.out.by_cell
    hyde                = HYDE.out.summary
    hyde_raw            = HYDE.out.raw
    pca_admixture       = PCA.out.distances.mix(PCA.out.files, ADMIXTURE_CV.out.cv, ADMIXTURE_CV.out.samples)
    admixture           = ADMIXTURE.out.q.mix(ADMIXTURE.out.log)
    mitogenome          = MITO_SUMMARY.out.mix(MITO_SEQUENCES.out.fasta, MITO_SEQUENCES.out.sources, MITO_ALIGN.out.aln,
                              flye_info)
    mito_tree           = MITO_TREE.out.files.mix(MITO_ALIGN.out.log)
    summary             = SUMMARY.out
    joint_vcfs          = JOINT_VCF.out.map { _set, vcf, tbi -> [vcf, tbi] }
}

// Subfolder of a file of the robustness grid: grid/<cell> for <cell>_*, else grid
def grid_folder(f) {
    def cell = f.name =~ /^([A-Za-z0-9]+_W[0-9]+_(NJ|ML))_/
    cell ? "07_twisst_robustness/grid/${cell[0][1]}" : '07_twisst_robustness/grid'
}

// Folder of each output in the results folder
output {
    inputs              { path '00_inputs' }
    heterozygosity      { path '01_heterozygosity' }
    depth               { path '01_heterozygosity/depth' }
    phasing             { path '02_phasing' }
    alignment_stats     { path '03_reference_alignment' }
    reference_alignment { path { name, _files -> "03_reference_alignment/${name}" } }
    ancestry_painting   { path '04_ancestry_painting' }
    d_statistics        { path '05_d_statistics' }
    twisst              { path '06_twisst' }
    twisst_outgroup     { path { og, _files -> "06_twisst/${og}" } }
    robustness          { path '07_twisst_robustness' }
    robustness_grid     { path { f -> grid_folder(f) } }
    robustness_cell     { path { cell, _files -> "07_twisst_robustness/grid/${cell}" } }
    hyde                { path '08_hyde' }
    hyde_raw            { path '08_hyde/raw' }
    pca_admixture       { path '09_pca_admixture' }
    admixture           { path '09_pca_admixture/admixture' }
    mitogenome          { path '10_mitogenome' }
    mito_tree           { path '10_mitogenome/iqtree' }
    summary             { path '.' }
    joint_vcfs          { path '_intermediate' }
}
