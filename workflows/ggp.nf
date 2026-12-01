/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { EUK_MAGS_GENERATION        } from './eukaryotic_mags_generation'
include { PROK_MAGS_GENERATION       } from './prokaryotic_mags_generation'

include { PREPROCESS_INPUT           } from '../subworkflows/local/preprocess_input/main'
include { BINNING                    } from '../subworkflows/local/binning/main'
include { UPLOAD_MAGS                } from '../subworkflows/local/upload'
include { UPLOAD_MAGS as UPLOAD_BINS } from '../subworkflows/local/upload'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow GGP {

    take:
    assembly_and_reads      // channel: [ val(meta), path(assembly), [ path(reads) ] ]
    input_binners_concoct   // channel: [ val(meta), path(bins_dir) ] or null - CONCOCT bins from the samplesheet
    input_binners_metabat   // channel: [ val(meta), path(bins_dir) ] or null - MetaBAT2 bins from the samplesheet
    input_binners_maxbin    // channel: [ val(meta), path(bins_dir) ] or null - MaxBin2 bins from the samplesheet
    input_jgi_depth         // channel: [ val(meta), path(depth) ] or null    - depth files from the samplesheet
    assembly_software_file  // path: run accession -> assembler

    main:

    if ( params.skip_euk && params.skip_prok ) {
        error("You skipped both prokaryotes and eukaryotes (--skip_euk and --skip_prok): there are no MAGs to generate.")
    }

    ch_versions = channel.empty()
    ch_log      = channel.empty()

    /*
    * --- Reads QC and decontamination ---
    */
    PREPARE_INPUT(
        assembly_and_reads,
        params.ref_genome
    )
    ch_versions = ch_versions.mix( PREPARE_INPUT.out.versions )

    /*
    * --- Binning: CONCOCT, MetaBAT2, MaxBin2 and depth files ---
    * results given in the samplesheet are reused
    */
    BINNING(
        PREPARE_INPUT.out.assembly_and_reads,
        input_binners_concoct,
        input_binners_metabat,
        input_binners_maxbin,
        input_jgi_depth
    )

    /*
    * --- Eukaryotic MAGs: EukCC bin merging, dRep, BUSCO/EukCC, CAT_pack ---
    */
    euk_mags         = channel.empty()  // [ [ fasta.gz ] ]
    euk_bins         = channel.empty()  // [ [ fasta.gz ] ]
    euk_mags_meta    = channel.empty()  // [ meta, fasta ] - meta holds the values for upload
    euk_bins_meta    = channel.empty()  // [ meta, fasta ]

    if ( !params.skip_euk ) {
        EUK_MAGS_GENERATION(
            PREPARE_INPUT.out.assembly_and_reads
                .join( BINNING.out.concoct_bins )
                .join( BINNING.out.metabat_bins )
                .join( BINNING.out.jgi_depth )
        )
        euk_mags      = EUK_MAGS_GENERATION.out.mags_fastas
        euk_bins      = EUK_MAGS_GENERATION.out.bins_fastas
        euk_mags_meta = EUK_MAGS_GENERATION.out.mags
        euk_bins_meta = EUK_MAGS_GENERATION.out.genomes
        ch_versions   = ch_versions.mix( EUK_MAGS_GENERATION.out.versions )
        ch_log        = ch_log.mix( EUK_MAGS_GENERATION.out.progress_log )
    }

    /*
    * --- Prokaryotic MAGs: Binette, decontamination, CheckM2, dRep, GTDB-Tk ---
    */
    prok_mags        = channel.empty()
    prok_bins        = channel.empty()
    prok_mags_meta   = channel.empty()
    prok_bins_meta   = channel.empty()

    if ( !params.skip_prok ) {
        // tuple( meta, concoct, maxbin, metabat, assembly, depth ), missing binner results are null
        PROK_MAGS_GENERATION(
            BINNING.out.concoct_bins
                .join( BINNING.out.maxbin_bins,      remainder: true )
                .join( BINNING.out.metabat_bins,     remainder: true )
                .join( PREPARE_INPUT.out.assemblies, remainder: true )
                .join( BINNING.out.jgi_depth,        remainder: true )
        )
        prok_mags      = PROK_MAGS_GENERATION.out.mags_fastas
        prok_bins      = PROK_MAGS_GENERATION.out.bins_fastas
        prok_mags_meta = PROK_MAGS_GENERATION.out.mags
        prok_bins_meta = PROK_MAGS_GENERATION.out.genomes
        ch_versions    = ch_versions.mix( PROK_MAGS_GENERATION.out.versions )
        ch_log         = ch_log.mix( PROK_MAGS_GENERATION.out.progress_log )
    }

    /*
    * --- ENA upload: table built from meta values ---
    */
    if ( params.upload_mags ) {
        UPLOAD_MAGS(
            euk_mags_meta.mix( prok_mags_meta ),
            euk_mags.mix( prok_mags ),
            assembly_software_file,
            "mags"
        )
        ch_versions = ch_versions.mix( UPLOAD_MAGS.out.versions )
    }

    if ( params.upload_bins ) {
        UPLOAD_BINS(
            euk_bins_meta.mix( prok_bins_meta ),
            euk_bins.mix( prok_bins ),
            assembly_software_file,
            "bins"
        )
        ch_versions = ch_versions.mix( UPLOAD_BINS.out.versions )
    }

    // TODO MultiQC: FastQC (raw and decontaminated reads), fastp, alignment samtools stats

    emit:
    versions         = ch_versions                                       // channel: [ versions.yml ]
    pipeline_logging = ch_log.collectFile(name: 'pipeline_logging.txt')
    euk_mags         = euk_mags   // channel: [ [ mags fasta.gz ] ]  study-level dereplicated
    euk_bins         = euk_bins   // channel: [ [ bins fasta.gz ] ]  per-run dereplicated (qs50)
    prok_mags        = prok_mags  // channel: [ [ mags fasta.gz ] ]
    prok_bins        = prok_bins  // channel: [ [ bins fasta.gz ] ]
}
