// ProteinOrtho and funannotate compare over the GenBank files of all genomes.

nextflow.enable.dsl = 2

include { FUNANNOTATE_COMPARE; PROTEINORTHO_NOSYNTENY } from '../modules/10_comparison.nf'

workflow COMPARE {

    take:
        gbks            // channel of GenBank files (funannotate annotate output)
        funannotate_db  // value channel

    main:
        def sorted_gbks = gbks.toSortedList { a, b -> a.name <=> b.name }
        def no_file = file("${projectDir}/assets/NO_FILE", checkIfExists: true)

        if (params.compare_proteinortho) {
            po_tsv = channel.value(file(params.compare_proteinortho, checkIfExists: true))
        }
        else if (params.compare_synteny.toString().toBoolean()) {
            po_tsv = channel.value(no_file)
        }
        else {
            PROTEINORTHO_NOSYNTENY(sorted_gbks)
            po_tsv = PROTEINORTHO_NOSYNTENY.out.tsv
        }

        FUNANNOTATE_COMPARE(sorted_gbks, funannotate_db, po_tsv)

    emit:
        compare_dir = FUNANNOTATE_COMPARE.out.compare_dir
        versions    = FUNANNOTATE_COMPARE.out.versions
}
