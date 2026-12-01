process DETECT_CONTAMINATION {

    label 'process_low'
    tag "${meta.id}"

    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/biopython:1.75':
        'quay.io/biocontainers/biopython:1.75' }"

    input:
    tuple val(meta), path(bin), path(summary), path(names)

    output:
    // cleaned bin keeps the original bin name (<bin>.fa) inside cleaned/
    tuple val(meta), path("cleaned/${bin.baseName}.fa")                                         , emit: cleaned_fasta
    tuple val(meta), path("${prefix}.contamination_contigs.txt"), path("${prefix}.cont-stats.tsv"), emit: contamination_stats
    tuple val("${task.process}"), val('python')   , eval("python --version 2>&1 | sed 's/Python //g'")           , topic: versions, emit: versions_python
    tuple val("${task.process}"), val('biopython'), eval("python -c 'import Bio; print(Bio.__version__)'")        , topic: versions, emit: versions_biopython

    // TODO: merge detect_contamination and select_seqs_notin_ids into a single python script
    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    detect_contamination.py -s ${summary} -n ${names} -i ${prefix}

    mkdir cleaned
    if [ -s "${prefix}.contamination_contigs.txt" ]; then
        echo "cleaning fasta"
        select_seqs_notin_ids.py -i ${bin} -d ${prefix}.contamination_contigs.txt -o cleaned/${bin.baseName}.fa
    else
        echo "no contamination"
        cp ${bin} cleaned/${bin.baseName}.fa
    fi
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    mkdir cleaned
    touch cleaned/${bin.baseName}.fa
    touch ${prefix}.contamination_contigs.txt
    touch ${prefix}.cont-stats.tsv
    """
}
