process FEATURED_ALIGNMENT {

    /*
    This module aligns reads to the reference using specified arguments and produces output in the form of FASTQ.GZ, BAM and BAM.BAI files.
    It also runs:
     - depth generation using jgi_summarize_bam_contig_depths if get_depth=true
     - concoct coverage table if get_concoct_table=true
    */

    label 'process_medium'

    tag "${meta.id} align to ${ref_fasta}"

    container 'quay.io/microbiome-informatics/bwa_metabat_concoct:2.3_2.16_1.1.0'

    input:
    tuple val(meta), path(reads), path(ref_fasta), path(index)  // index: bwa-mem2 index directory (nf-core BWAMEM2_INDEX)
    val(get_depth)
    val(get_concoct_table)
    val(bed)

    output:
    tuple val(meta), path("*.txt.gz")                     , emit: depth
    tuple val(meta), path("*.tsv"), path("concoct*.fasta"), emit: concoct_data
    tuple val(meta), path("*.idxstats")                   , emit: idxstidxstatsats
    tuple val("${task.process}"), val('bwa-mem2'), eval('bwa-mem2 version 2>/dev/null | grep -o -E "[0-9]+(\\.[0-9]+)+"'), topic: versions, emit: versions_bwamem2
    tuple val("${task.process}"), val('samtools'), eval("samtools version | sed '1!d;s/.* //'")                              , topic: versions, emit: versions_samtools
    tuple val("${task.process}"), val('metabat2'), eval("metabat2 --help 2>&1 | head -n 2 | tail -n 1 | sed -n 's/.*version \\([^;]*\\);.*/\\1/p'"), topic: versions, emit: versions_metabat2
    tuple val("${task.process}"), val('concoct') , eval("concoct --version 2>&1 | sed 's/concoct //'")                     , topic: versions, emit: versions_concoct

    script:

    def prefix = task.ext.prefix ?: "${meta.id}"

    def samtools_args = task.ext.alignment_args

    def jgi_summarize_bam_contig_depths_args = task.ext.jgi_summarize_bam_contig_depths_args ?: ''

    def concoct_cut_up_fasta_args = task.ext.concoct_cut_up_fasta_args ?: ''
    def concoct_bedfile    = bed ? "-b ${prefix}.bed" : ""
    def concoct_prefix = task.ext.concoct_prefix ?: "concoct_${meta.id}"
    def concoct_coverage_table_args       = task.ext.concoct_coverage_table_args ?: ''

    """
    mkdir -p output
    INDEX=\$(find -L ${index} -name "*.amb" | sed 's/\\.amb\$//')

    echo " ---> mapping files to assembly"
    bwa-mem2 mem -M \
      -t ${task.cpus} \
      \$INDEX \
      ${reads} | \
    samtools view -@ ${task.cpus} ${samtools_args} - | \
    samtools sort -@ ${task.cpus} -O bam - -o output/${meta.id}_sorted.bam

    echo " ---> samtools index sorted bam"
    samtools index -@ ${task.cpus} output/${meta.id}_sorted.bam

    echo " ---> samtools idxstats sorted bam"
    samtools idxstats --threads ${task.cpus-1} output/${meta.id}_sorted.bam > ${prefix}.assembly.idxstats

    if [[ "$get_depth" == "true" ]]; then
        echo " ---> depth generation"
        jgi_summarize_bam_contig_depths \
            --outputDepth ${prefix}.txt \
            $jgi_summarize_bam_contig_depths_args \
            output/${meta.id}_sorted.bam
        bgzip --threads $task.cpus ${prefix}.txt
    else
        touch ${prefix}.txt.gz
    fi

    if [[ "$get_concoct_table" == "true" ]]; then
        echo " ---> uncompress fasta"
        mkdir -p fasta_outdir
        export target_file=\$(readlink -f $ref_fasta)
        gunzip -c \$target_file > fasta_outdir/${ref_fasta.baseName}
        echo "\$target_file uncompressed into fasta_outdir/${ref_fasta.baseName}"
        echo " ---> concoct cut up fasta"
        cut_up_fasta.py \
            fasta_outdir/${ref_fasta.baseName} \
            $concoct_cut_up_fasta_args \
            $concoct_bedfile \
            > ${concoct_prefix}.fasta

        echo " ---> concoct coverage table"
        concoct_coverage_table.py \
            ${prefix}.bed \
            output/${meta.id}_sorted.bam \
            $concoct_coverage_table_args \
            > ${concoct_prefix}.tsv
    else
        touch ${concoct_prefix}.tsv
    fi

    rm -rf fasta_outdir output
    """
}
