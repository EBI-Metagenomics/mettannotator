process KOFAM_GETDB {

    tag "KOfam"

    label 'process_single'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    publishDir "${params.dbs}", mode: "copy"

    input:
    path profiles   // profiles.tar.gz from GenomeNet
    path ko_list    // ko_list.gz from GenomeNet

    output:
    tuple path("kofam/kofam_modified.hmm"), path("kofam/ko_list"), env("VERSION"), emit: kofam_db
    path "kofam/VERSION.txt",                                                      emit: db_version_file

    script:
    // KEGG data can't be redistributed, so KOfam is built from the current GenomeNet release, as
    // --generate_kofam_db in EBI-Metagenomics/reference-databases-preprocessing-pipeline does.
    // GenomeNet doesn't version KOfam, so the release is labelled with the download month.
    """
    prepare_kofam.py --profiles ${profiles} --ko-list ${ko_list} --outdir kofam

    VERSION=\$(date +%Y_%m)
    echo "\${VERSION}" > kofam/VERSION.txt
    """

    stub:
    """
    mkdir -p kofam
    touch kofam/kofam_modified.hmm kofam/ko_list
    VERSION=\$(date +%Y_%m)
    echo "\${VERSION}" > kofam/VERSION.txt
    """
}
