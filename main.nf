#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    ebi-metagenomics/genomes-generation
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/ebi-metagenomics/genomes-generation
----------------------------------------------------------------------------------------
*/

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS / WORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FINALIZE_LOGGING            } from './modules/local/utils'

include { CUSTOM_DUMPSOFTWAREVERSIONS } from './modules/nf-core/custom/dumpsoftwareversions/main'

include { INPUT_GENERATION            } from './subworkflows/local/input_generation/main'
include { PIPELINE_INITIALISATION     } from './subworkflows/local/pipeline_initialisation'

include { GGP                         } from './workflows/ggp'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    ch_versions = Channel.empty()

    PIPELINE_INITIALISATION (
        args
    )
    ch_versions = ch_versions.mix( PIPELINE_INITIALISATION.out.versions )

    INPUT_GENERATION ()
    ch_versions = ch_versions.mix( INPUT_GENERATION.out.versions )

    GGP (
        INPUT_GENERATION.out.assembly_and_reads,
        INPUT_GENERATION.out.concoct_bins,
        INPUT_GENERATION.out.metabat_bins,
        INPUT_GENERATION.out.maxbin_bins,
        INPUT_GENERATION.out.jgi_depth,
        INPUT_GENERATION.out.assembly_software
    )
    ch_versions = ch_versions.mix( GGP.out.versions )

    CUSTOM_DUMPSOFTWAREVERSIONS (
        ch_versions.unique().collectFile(name: 'collated_versions.yml')
    )

    FINALIZE_LOGGING (
        GGP.out.pipeline_logging, 
        "structured_pipeline_logging_by_runs.txt"
    )
}
