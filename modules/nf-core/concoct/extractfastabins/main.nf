// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CONCOCT_EXTRACTFASTABINS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b4/b414706a0ce09cd26055f920ea4d7db8e6e0a4845f806f0918e9792a2c847f95/data'
        : 'community.wave.seqera.io/library/concoct_setuptools:7d62fa8e6704b1fe'}"

    input:
    tuple val(meta), path(original_fasta), path(csv)

    output:
    tuple val(meta), path("${meta.id}_concoct_bins"), emit: fasta
    tuple val("${task.process}"), val('concoct'), eval("concoct --version 2>&1 | sed -n 's/concoct //p'"), topic: versions, emit: versions_concoct

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${prefix} ${meta.id}_concoct_bins

    extract_fasta_bins.py \\
        ${args} \\
        ${original_fasta} \\
        ${csv} \\
        --output_path ${prefix}

    ## Rename 1.fa -> <prefix>_concoct_1.fa to disambiguate bins between samples.
    ## The output folder stays empty if CONCOCT produced no bins.
    shopt -s nullglob
    for i in ${prefix}/*.fa; do
        mv \${i} ${meta.id}_concoct_bins/${prefix}_concoct_\$(basename \${i} .fa).fa
    done
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir -p ${meta.id}_concoct_bins
    touch ${meta.id}_concoct_bins/${prefix}_concoct_1.fa
    """
}
