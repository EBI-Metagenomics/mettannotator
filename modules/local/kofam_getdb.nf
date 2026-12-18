process KOFAM_GETDB {

    tag "KOfam"

    label 'process_single'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    publishDir "${params.dbs}", mode: "copy"

    input:
    path profiles   // profiles.tar.gz from a GenomeNet KOfam archive
    path ko_list    // ko_list.gz from the same archive
    val version     // the archive's date, e.g. 2026-10-01

    output:
    tuple path("kofam/kofam_modified.hmm"), path("kofam/ko_list"), env("VERSION"), emit: kofam_db
    path "kofam/VERSION.txt",                                                      emit: db_version_file

    script:
    // KEGG data can't be redistributed, so KOfam is built from a dated GenomeNet archive
    // (https://www.genome.jp/ftp/db/kofam/archives/), as --generate_kofam_db in
    // EBI-Metagenomics/reference-databases-preprocessing-pipeline does. The archive date is the version.
    """
    prepare_kofam.py --profiles ${profiles} --ko-list ${ko_list} --outdir kofam

    VERSION="${version}"
    echo "\${VERSION}" > kofam/VERSION.txt
    """

    stub:
    """
    mkdir -p kofam
    touch kofam/kofam_modified.hmm kofam/ko_list
    VERSION="${version}"
    echo "\${VERSION}" > kofam/VERSION.txt
    """
}
