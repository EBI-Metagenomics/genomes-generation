/*
 * Pipeline input: samplesheet, data download and assembly software table
 *
 * 1. Samplesheet - params.samplesheet, or generated from the ENA assembly and raw reads studies
 *                  (params.ena_assembly_study_accession, params.ena_raw_reads_study_accession)
 * 2. Download    - assemblies and reads from FIRE (S3) with --download_data
 * 3. Existing results given in the samplesheet: CONCOCT, MetaBAT2, MaxBin2 bins and depth files
 * 4. Assembly software table (run \t assembler) - params.assembly_software_file, or built from the
 *    samplesheet `assembler` column; copied to <outdir>/input/
 */

include { samplesheetToList                                   } from 'plugin/nf-schema'

include { GENERATE_INPUT_SAMPLESHEET                          } from '../../../modules/local/generate_input_samplesheet/main'
include { DOWNLOAD_FROM_FIRE as DOWNLOAD_FROM_FIRE_READS      } from '../../../modules/local/download_from_fire/main'
include { DOWNLOAD_FROM_FIRE as DOWNLOAD_FROM_FIRE_ASSEMBLIES } from '../../../modules/local/download_from_fire/main'


workflow INPUT_GENERATION {

    main:

    ch_versions = channel.empty()
    schema      = "${projectDir}/assets/schema_input.json"

    /*
    * --- samplesheet: given or generated from ENA ---
    * row: [ meta, fastq_1, fastq_2, assembly_fasta, concoct_bins, metabat_bins, maxbin_bins, jgi_depth ]
    */
    if ( params.samplesheet ) {
        samplesheet_rows = channel.fromList( samplesheetToList(params.samplesheet, schema) )
    }
    else {
        GENERATE_INPUT_SAMPLESHEET(
            params.ena_assembly_study_accession,
            params.ena_raw_reads_study_accession
        )
        ch_versions = ch_versions.mix( GENERATE_INPUT_SAMPLESHEET.out.versions )

        samplesheet_rows = GENERATE_INPUT_SAMPLESHEET.out.samplesheet
            .flatMap { samplesheet_file -> samplesheetToList(samplesheet_file, schema) }
    }

    // meta.single_end: no fastq_2
    samplesheet = samplesheet_rows
        .map { meta, fq1, fq2, assembly, concoct, metabat, maxbin, depth ->
            def single_end = (fq2 == [])
            [ meta + [ single_end: single_end ], single_end ? [ fq1 ] : [ fq1, fq2 ], assembly, concoct, metabat, maxbin, depth ]
        }

    samplesheet_assembly_and_reads = samplesheet
        .map { meta, reads, assembly, _concoct, _metabat, _maxbin, _depth -> [ meta, assembly, reads ] }

    /*
    * --- download assemblies and reads from FIRE ---
    */
    assembly_and_reads = samplesheet_assembly_and_reads

    if ( params.download_data ) {
        DOWNLOAD_FROM_FIRE_READS(
            samplesheet_assembly_and_reads.map { meta, _assembly, reads -> [ meta, reads ] }
        )
        ch_versions = ch_versions.mix( DOWNLOAD_FROM_FIRE_READS.out.versions )

        DOWNLOAD_FROM_FIRE_ASSEMBLIES(
            samplesheet_assembly_and_reads.map { meta, assembly, _reads -> [ meta, [ assembly ] ] }
        )
        ch_versions = ch_versions.mix( DOWNLOAD_FROM_FIRE_ASSEMBLIES.out.versions )

        assembly_and_reads = DOWNLOAD_FROM_FIRE_ASSEMBLIES.out.downloaded_files
            .join( DOWNLOAD_FROM_FIRE_READS.out.downloaded_files )
    }

    /*
    * --- existing results from the samplesheet (null if not given) ---
    */
    existing = samplesheet
        .multiMap { meta, _reads, _assembly, concoct, metabat, maxbin, depth ->
            concoct:   concoct ? [ meta, concoct ] : null
            metabat:   metabat ? [ meta, metabat ] : null
            maxbin:    maxbin  ? [ meta, maxbin  ] : null
            jgi_depth: depth   ? [ meta, depth   ] : null
        }

    /*
    * --- assembly software table, copied to <outdir>/input/ ---
    */
    if ( params.assembly_software_file ) {
        assembly_software = channel.value( file(params.assembly_software_file, checkIfExists: true) )
        assembly_software.subscribe { software_file -> software_file.copyTo("${params.outdir}/input/${software_file.name}") }
    }
    else {
        assembly_software = samplesheet_assembly_and_reads
            .map { meta, _assembly, _reads -> "${meta.id}\t${meta.assembler}" }
            .collectFile( name: 'assembly_software.tsv', newLine: true, sort: true, storeDir: "${params.outdir}/input" )
    }

    emit:
    assembly_and_reads = assembly_and_reads  // channel: [ val(meta), path(assembly), [ path(reads) ] ]
    concoct_bins       = existing.concoct    // channel: [ val(meta), path(bins_dir) ] or null
    metabat_bins       = existing.metabat    // channel: [ val(meta), path(bins_dir) ] or null
    maxbin_bins        = existing.maxbin     // channel: [ val(meta), path(bins_dir) ] or null
    jgi_depth          = existing.jgi_depth  // channel: [ val(meta), path(depth) ] or null
    assembly_software  = assembly_software   // channel: path(tsv) - run \t assembler
    versions           = ch_versions         // channel: [ path(versions.yml) ]
}
