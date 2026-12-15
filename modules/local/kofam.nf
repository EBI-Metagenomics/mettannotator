/*
 * KEGG orthology (KO) assignment with KOfam, and KEGG module completeness per genome.
 */

process KOFAM_HMMSEARCH {

    tag "${meta.prefix}"

    label 'process_medium'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'https://depot.galaxyproject.org/singularity/hmmer:3.4--hdbdd923_1' :
        'biocontainers/hmmer:3.4--hdbdd923_1' }"

    input:
    tuple val(meta), path(faa)
    tuple path(kofam_hmm), path(ko_list), val(db_version)

    output:
    tuple val(meta), path("${meta.prefix}_kofam.domtblout"), emit: domtblout
    path "versions.yml",                                     emit: versions

    script:
    """
    hmmsearch \\
        --cpu ${task.cpus} \\
        --noali \\
        --cut_ga \\
        --domtblout ${meta.prefix}_kofam.domtblout \\
        -o /dev/null \\
        ${kofam_hmm} \\
        ${faa}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hmmer: \$(hmmsearch -h | grep -o '^# HMMER [0-9.]*' | sed 's/^# HMMER *//')
        kofam: ${db_version}
    END_VERSIONS
    """

    stub:
    """
    touch ${meta.prefix}_kofam.domtblout
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        hmmer: 3.4
        kofam: ${db_version}
    END_VERSIONS
    """
}


process KOFAM_TO_KOS {

    tag "${meta.prefix}"

    label 'process_single'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'https://depot.galaxyproject.org/singularity/python:3.12' :
        'biocontainers/python:3.12' }"

    input:
    tuple val(meta), path(domtblout)
    tuple path(kofam_hmm), path(ko_list), val(db_version)

    output:
    tuple val(meta), path("${meta.prefix}_kos_per_protein.tsv"), emit: kos_per_protein
    tuple val(meta), path("${meta.prefix}_ko_summary.tsv"),      emit: ko_summary
    tuple val(meta), path("${meta.prefix}_kos.txt"),             emit: kos
    path "versions.yml",                                         emit: versions

    script:
    """
    kofam_to_kos.py \\
        --domtblout ${domtblout} \\
        --ko-list ${ko_list} \\
        --prefix ${meta.prefix}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python --version 2>&1 | sed 's/Python //g')
    END_VERSIONS
    """

    stub:
    """
    printf 'protein_id\\tkos\\n' > ${meta.prefix}_kos_per_protein.tsv
    printf 'ko\\tdescription\\tproteins\\n' > ${meta.prefix}_ko_summary.tsv
    touch ${meta.prefix}_kos.txt
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: 3.12
    END_VERSIONS
    """
}


process KEGG_MODULES_COMPLETENESS {

    tag "${meta.prefix}"

    label 'process_single'

    container "${ workflow.containerEngine in ['singularity', 'apptainer'] ?
        'https://depot.galaxyproject.org/singularity/kegg-pathways-completeness:1.4.4--pyhdfd78af_0' :
        'biocontainers/kegg-pathways-completeness:1.4.4--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(kos)

    output:
    tuple val(meta), path("${meta.prefix}_kegg_modules_completeness.tsv"), emit: completeness
    path "versions.yml",                                                   emit: versions

    script:
    // All the genome's KOs are pooled (--input-list), giving one completeness value per KEGG module.
    // A genome without KOs gets the table header only.
    """
    if [ -s ${kos} ]; then
        give_completeness --input-list ${kos} --outdir completeness --outprefix ${meta.prefix}
        mv completeness/${meta.prefix}_pathways.tsv ${meta.prefix}_kegg_modules_completeness.tsv
    else
        printf 'module_accession\\tcompleteness\\tpathway_name\\tpathway_class\\tmatching_ko\\tmissing_ko\\n' \\
            > ${meta.prefix}_kegg_modules_completeness.tsv
    fi

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kegg-pathways-completeness: \$(give_completeness --version | cut -d' ' -f2)
    END_VERSIONS
    """

    stub:
    """
    printf 'module_accession\\tcompleteness\\tpathway_name\\tpathway_class\\tmatching_ko\\tmissing_ko\\n' \\
        > ${meta.prefix}_kegg_modules_completeness.tsv
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        kegg-pathways-completeness: 1.4.4
    END_VERSIONS
    """
}
