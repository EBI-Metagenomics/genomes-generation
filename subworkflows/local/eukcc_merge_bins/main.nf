/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { LINKTABLE_AND_ALIGNMENT           } from '../../modules/local/linktable_and_alignment/main'
include { EUKCC as EUKCC                    } from '../../modules/local/eukcc/folder/main'

/*
    ~~~~~~~~~~~~~~~~~~~~~~~~
     EukCC subworkflow
    ~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow EUKCC_MERGE {
    take:
    assemblies_reads_bins_depth  // tuple( meta, assembly_file, [raw_reads], bins, depths )

    main:

    ch_versions = Channel.empty()
    ch_log      = Channel.empty()

    /* split the inputs */
    assemblies_reads_bins_depth.multiMap { meta, assembly, reads, bin_folder, depths ->
        assembly: [ meta, assembly ]
        reads: [ meta, reads ]
        bin_folder: [ meta, bin_folder ]
        depths: [ meta, depths ]
    }.set {
        input
    }

    /*
    * eukcc linktable.py
    * output: tuple(meta, links.csv)
    */
    LINKTABLE_AND_ALIGNMENT(
        input.reads.join(input.assembly).join(input.bin_folder).join(input.depths)
    )
    ch_versions = ch_versions.mix( LINKTABLE_AND_ALIGNMENT.out.versions )


    EUKCC (
        LINKTABLE_AND_ALIGNMENT.out.links_table.join( input.bin_folder ),
        file(params.eukcc_db, checkIfExists: true)
    )
    ch_log = ch_log.mix (EUKCC.out.progress_log )


    emit:
    eukcc_csv                 = EUKCC.out.eukcc_csv
    eukcc_merged_bins         = EUKCC.out.eukcc_merged_bins
    versions_eukcc            = EUKCC.out.versions_eukcc  // channel: [ val(process), val('eukcc'), val(version) ]
    samtools_idxstats         = LINKTABLE_AND_ALIGNMENT.out.idxstats
    versions                  = ch_versions
    progress_log              = ch_log
}