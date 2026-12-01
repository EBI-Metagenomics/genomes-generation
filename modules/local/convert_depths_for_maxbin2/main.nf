process CONVERT_DEPTHS_FOR_MAXBIN2 {

    label 'process_low'
    tag "${meta.id}"

    //conda "bioconda::bioawk=1.0"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bioawk:1.0--hed695b0_5' :
        'quay.io/biocontainers/bioawk:1.0--hed695b0_5' }"

    input:
    tuple val(meta), path(fasta), path(depth)

    output:
    tuple val(meta), path(fasta), path("*_mb2_depth.txt"), emit: output
    tuple val("${task.process}"), val('bioawk'), eval("bioawk --version | cut -f 3 -d ' '"), topic: versions, emit: versions_bioawk

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    gunzip -f $depth
    bioawk -t '{ { if (NR > 1) { { print \$1, \$3 } } } }' ${depth.toString() - '.gz'} > ${prefix}_mb2_depth.txt
    """
}
