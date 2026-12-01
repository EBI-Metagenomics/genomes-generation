// Copyright (c) the nf-core community under an open-source MIT license.
// See https://github.com/nf-core/modules for full license, file patching instructions and upstream contributing.

include { CONCOCT_CONCOCT              } from '../../../modules/nf-core/concoct/concoct/main.nf'
include { CONCOCT_MERGECUTUPCLUSTERING } from '../../../modules/nf-core/concoct/mergecutupclustering/main.nf'
include { CONCOCT_EXTRACTFASTABINS     } from '../../../modules/nf-core/concoct/extractfastabins/main.nf'

workflow FASTA_BINNING_CONCOCT {

    take:
    ch_fasta          // channel (mandatory): [ val(meta), [ fasta ] ] (uncompressed raw contigs from assembly)
    ch_concoct_input  // channel (mandatory): [ val(meta), [ tsv ], [ cutup_fasta ] ] (coverage table and cut-up contigs, pre-computed by FEATURED_ALIGNMENT. meta must correspond to ch_fasta)

    main:
    // cut_up_fasta.py and concoct_coverage_table.py are run inside FEATURED_ALIGNMENT,
    // together with read mapping, so the BAM never has to be written out or staged again.
    CONCOCT_CONCOCT( ch_concoct_input )

    CONCOCT_MERGECUTUPCLUSTERING ( CONCOCT_CONCOCT.out.clustering_csv )

    ch_mergecutupclustering_for_extractfastabins = ch_fasta
                                                    .join(CONCOCT_MERGECUTUPCLUSTERING.out.csv, failOnMismatch: false)

    CONCOCT_EXTRACTFASTABINS ( ch_mergecutupclustering_for_extractfastabins )

    emit:
    coverage_table      = ch_concoct_input.map { meta, tsv, _cutup_fasta -> [ meta, tsv ] } // channel: [ val(meta), [ tsv ] ]

    original_csv        = CONCOCT_CONCOCT.out.original_data_csv    // channel: [ val(meta), [ csv ] ]
    raw_clustering_csv  = CONCOCT_CONCOCT.out.clustering_csv       // channel: [ val(meta), [ csv ] ]
    pca_original        = CONCOCT_CONCOCT.out.pca_components_csv   // channel: [ val(meta), [ csv ] ]
    pca_transformed     = CONCOCT_CONCOCT.out.pca_transformed_csv  // channel: [ val(meta), [ csv ] ]

    cluster_table       = CONCOCT_MERGECUTUPCLUSTERING.out.csv     // channel: [ val(meta), [ csv ] ]
    bins                = CONCOCT_EXTRACTFASTABINS.out.fasta       // channel: [ val(meta), path(<id>_concoct_bins) ]

}
