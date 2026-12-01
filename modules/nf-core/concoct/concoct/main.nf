// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

process CONCOCT_CONCOCT {
    tag "${meta.id}"
    label 'process_high'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/b4/b414706a0ce09cd26055f920ea4d7db8e6e0a4845f806f0918e9792a2c847f95/data'
        : 'community.wave.seqera.io/library/concoct_setuptools:7d62fa8e6704b1fe'}"

    input:
    tuple val(meta), path(coverage_file), path(fasta)

    output:
    tuple val(meta), path("*_args.txt")                    , optional: true, emit: args_txt
    tuple val(meta), path("*_clustering_gt*.csv")                           , emit: clustering_csv
    tuple val(meta), path("*_log.txt")                     , optional: true, emit: log_txt
    tuple val(meta), path("*_original_data_gt*.csv")       , optional: true, emit: original_data_csv
    tuple val(meta), path("*_PCA_components_data_gt*.csv") , optional: true, emit: pca_components_csv
    tuple val(meta), path("*_PCA_transformed_data_gt*.csv"), optional: true, emit: pca_transformed_csv
    tuple val("${task.process}"), val('concoct'), eval('concoct --version | cut -d " " -f2'), emit: versions_concoct, topic: versions

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set +e
    concoct \\
        ${args} \\
        --threads ${task.cpus} \\
        --coverage_file ${coverage_file} \\
        --composition_file ${fasta} \\
        -b ${prefix}
    CONCOCT_EXITCODE="\$?"
    set -e

    # CONCOCT exits with 255 when no contig passes the length threshold.
    # Treat that as "no bins" (empty clustering) instead of a failure.
    if [ "\$CONCOCT_EXITCODE" -ne 0 ]; then
        if [ "\$CONCOCT_EXITCODE" -eq 255 ] && grep -qs "Not enough contigs pass the threshold filter." "${prefix}_log.txt"; then
            echo "CONCOCT: not enough contigs pass the threshold filter - producing empty clustering"
            touch ${prefix}_clustering_gt.csv
        else
            echo "CONCOCT failed with exit code \$CONCOCT_EXITCODE" >&2
            exit \$CONCOCT_EXITCODE
        fi
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_args.txt
    touch ${prefix}_clustering_gt1000.csv
    touch ${prefix}_log.txt
    touch ${prefix}_original_data_gt1000.csv
    touch ${prefix}_PCA_components_data_gt1000.csv
    touch ${prefix}_PCA_transformed_data_gt1000.csv

    """
}
