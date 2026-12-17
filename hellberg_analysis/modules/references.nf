// modules/references.nf -- Published marker sequences: GenBank records and Dryad files, sorted by locus.

process FETCH_GENBANK {
    tag "${source}"
    container 'community.wave.seqera.io/library/python:3.12.13--bf5c18fa662d47d8'

    input:
    tuple val(source), val(term)

    output:
    tuple val(source), path("${source}.gb")

    script:
    """
    fetch_genbank.py --term '${term}' --out ${source}.gb
    """
}

process PARSE_REFERENCES {
    container 'community.wave.seqera.io/library/python:3.12.13--bf5c18fa662d47d8'

    input:
    path gbs, stageAs: 'gb/*'
    val sources                    // source=gb/<source>.gb, space-separated
    path rules
    path loci
    path dryad_dir
    path dryad_files
    path dryad_species

    output:
    path 'refs/*.fa', emit: fasta
    path 'refs/references.tsv', emit: meta

    script:
    def dryad = dryad_dir.name != 'NO_DRYAD' ?
        "--dryad_dir ${dryad_dir} --dryad_files ${dryad_files} --dryad_species ${dryad_species}" : ''
    """
    parse_references.py --gb ${sources} --rules ${rules} --loci ${loci} ${dryad} --outdir refs
    """
}
