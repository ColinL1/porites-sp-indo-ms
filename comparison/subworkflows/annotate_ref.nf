// Gene models, proteins and functional annotation of every genome.

nextflow.enable.dsl = 2

include { PREP_REF_ANNOTATION; DROP_UNTRANSLATABLE; FUNANNOTATE_GENE_IDS } from '../modules/10_comparison.nf'
include { EXTRACT_PROTEINS } from '../modules/07_extract_proteins.nf'
include { PHOBIUS_RUN; INTERPROSCAN; EGGNOG_MAPPER; FUNANNOTATE_ANNOTATE } from '../modules/08_functional_annotation.nf'

workflow ANNOTATE_REF {

    take:
        genomes         // [sp, fasta, gff]
        funannotate_db  // value channel
        eggnog_db       // value channel

    main:
        // placeholders of the optional steps
        def no_ipr = file("${projectDir}/assets/NO_IPRSCAN.xml", checkIfExists: true)
        def no_pho = file("${projectDir}/assets/NO_PHOBIUS.txt", checkIfExists: true)

        PREP_REF_ANNOTATION(genomes)

        def models = PREP_REF_ANNOTATION.out.gff3
        if (params.drop_untranslatable.toString().toBoolean()) {
            DROP_UNTRANSLATABLE(PREP_REF_ANNOTATION.out.gff3.join(PREP_REF_ANNOTATION.out.assembly))
            models = DROP_UNTRANSLATABLE.out.gff3
        }
        EXTRACT_PROTEINS(models.join(PREP_REF_ANNOTATION.out.assembly))
        FUNANNOTATE_GENE_IDS(models)

        EGGNOG_MAPPER(EXTRACT_PROTEINS.out.proteins_faa, eggnog_db)

        // InterProScan: local install, or container and data
        def ipr_ch = EXTRACT_PROTEINS.out.proteins_faa.map { sp, _p -> tuple(sp, no_ipr) }
        def ipr_local     = params.interproscan_dir && file("${params.interproscan_dir}/interproscan.sh").exists()
        def ipr_container = !params.interproscan_dir && params.interproscan_data &&
            file(params.interproscan_data).exists()
        if (ipr_local || ipr_container) {
            INTERPROSCAN(
                EXTRACT_PROTEINS.out.proteins_faa,
                channel.value(file(ipr_local ? params.interproscan_dir : params.interproscan_data))
            )
            ipr_ch = INTERPROSCAN.out.iprscan_xml
        } else {
            log.warn "InterProScan skipped: interproscan_dir and interproscan_data are not set or do not exist. " +
                     "The annotations have no InterPro domains and none of their GO terms."
        }

        def pho_ch = EXTRACT_PROTEINS.out.proteins_faa.map { sp, _p -> tuple(sp, no_pho) }
        if (params.run_phobius.toString().toBoolean()) {
            PHOBIUS_RUN(
                EXTRACT_PROTEINS.out.proteins_faa,
                channel.value(file(params.phobius_dir, checkIfExists: true))
            )
            pho_ch = PHOBIUS_RUN.out.phobius_results
        } else {
            log.warn "Phobius skipped (run_phobius = false): no signal peptides or transmembrane segments."
        }

        FUNANNOTATE_ANNOTATE(
            FUNANNOTATE_GENE_IDS.out.gff3
                .join(PREP_REF_ANNOTATION.out.assembly)
                .join(EGGNOG_MAPPER.out.eggnog_anno)
                .join(ipr_ch)
                .join(pho_ch),
            funannotate_db
        )

    emit:
        gbk          = FUNANNOTATE_ANNOTATE.out.gbk          // [sp, <sp>.gbk]
        prepared     = PREP_REF_ANNOTATION.out.gff3
        proteins     = EXTRACT_PROTEINS.out.proteins_faa
        eggnog       = EGGNOG_MAPPER.out.eggnog_anno
        iprscan      = ipr_ch
        phobius      = pho_ch
        annotate_dir = FUNANNOTATE_ANNOTATE.out.anno_dir
        stats_json   = FUNANNOTATE_ANNOTATE.out.stats_json
        seqmap       = PREP_REF_ANNOTATION.out.seqmap
        prep_summary = PREP_REF_ANNOTATION.out.summary
}
