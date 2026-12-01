/*
 * Clean bins with CAT_pack and filter chimeric bins with GUNC
 *
 * Per bin:
 *   gunzip (if compressed) ->
 *   CAT_pack contigs -> add_names --only_official -> summarise
 *   -> DETECT_CONTAMINATION: remove contigs from contaminating taxa (top rank / phylum)
 *   -> GUNC: drop bins that GUNC still flags as chimeric
 *
 * All processes report their versions on the `versions` topic.
 */
include { CATPACK_CONTIGS                             } from '../../../modules/nf-core/catpack/contigs/main'
include { CATPACK_ADDNAMES as CATPACK_ADDNAMES_CONTIGS } from '../../../modules/nf-core/catpack/addnames/main'
include { CATPACK_SUMMARISE                           } from '../../../modules/nf-core/catpack/summarise/main'
include { GUNC_RUN                                    } from '../../../modules/nf-core/gunc/run/main'
include { GUNZIP as GUNZIP_BINS                       } from '../../../modules/nf-core/gunzip/main'

include { DETECT_CONTAMINATION                        } from '../../../modules/local/detect_contamination/main'

// A bin is chimeric when all three GUNC scores are above these thresholds
def guncThresholds() {
    return [
        clade_separation_score         : 0.45,
        contamination_portion          : 0.05,
        reference_representation_score : 0.5,
    ]
}

workflow CLEAN_AND_FILTER_BINS {

    take:
    ch_bins  // channel: [ val(meta), [ bin.fa, ... ] ]

    main:

    // One task per bin. Give every bin its own meta so per-bin outputs can be joined.
    // meta.id is the bin name without the .fa/.fasta/.fna(.gz) extension.
    ch_bin_input = ch_bins
        .transpose()
        .map { meta, bin ->
            def bin_id = bin.name.replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '')
            [ meta + [ id: bin_id, sample_id: meta.id ], bin ]
        }
        .branch { _meta, bin ->
            gzipped: bin.name.endsWith('.gz')
            plain:   true
        }

    // DETECT_CONTAMINATION and GUNC need uncompressed bins (nf-core Binette writes .fa.gz)
    GUNZIP_BINS( ch_bin_input.gzipped )

    ch_bin = ch_bin_input.plain.mix( GUNZIP_BINS.out.gunzip )

    ch_cat_db       = [ [ id: 'cat_db' ],       file("${params.cat_db}/db",  checkIfExists: true) ]
    ch_cat_taxonomy = [ [ id: 'cat_taxonomy' ], file("${params.cat_db}/tax", checkIfExists: true) ]

    /*
    * --- classify contigs with CAT_pack ---
    */
    CATPACK_CONTIGS(
        ch_bin,
        ch_cat_db,
        ch_cat_taxonomy,
        [ [], [] ],  // no pre-computed proteins
        [ [], [] ]   // no pre-computed DIAMOND alignment
    )

    CATPACK_ADDNAMES_CONTIGS(
        CATPACK_CONTIGS.out.contig2classification,
        ch_cat_taxonomy
    )

    // classification and contigs of the same bin must arrive together
    ch_summarise_input = CATPACK_ADDNAMES_CONTIGS.out.txt
        .join( ch_bin, failOnMismatch: true )
        .multiMap { meta, names, bin ->
            classification: [ meta, names ]
            contigs:        [ meta, bin ]
        }

    CATPACK_SUMMARISE(
        ch_summarise_input.classification,
        ch_summarise_input.contigs
    )

    /*
    * --- remove contaminating contigs ---
    * input: [ meta, bin, summary, names ]
    */
    DETECT_CONTAMINATION(
        ch_bin
            .join( CATPACK_SUMMARISE.out.txt,        failOnMismatch: true )
            .join( CATPACK_ADDNAMES_CONTIGS.out.txt, failOnMismatch: true )
    )

    /*
    * --- filter chimeric bins with GUNC ---
    */
    GUNC_RUN(
        DETECT_CONTAMINATION.out.cleaned_fasta,
        file(params.gunc_db, checkIfExists: true)
    )

    ch_gunc = GUNC_RUN.out.maxcss_level_tsv
        .join( DETECT_CONTAMINATION.out.cleaned_fasta, failOnMismatch: true )
        .map { meta, maxcss_tsv, fasta ->
            def thresholds = guncThresholds()
            def rows = maxcss_tsv.splitCsv( header: true, sep: '\t' )
            def missing = rows ? (['genome'] + thresholds.keySet()).findAll { column -> !rows[0].containsKey(column) } : []
            if ( missing ) {
                error("GUNC output ${maxcss_tsv.name} for ${meta.id} has no column(s) ${missing}")
            }
            // non-numeric scores (nan, when GUNC cannot score a genome) do not count as chimeric
            def chimeric = rows.findAll { row ->
                thresholds.every { column, threshold ->
                    row[column]?.isNumber() && row[column].toDouble() > threshold
                }
            }.collect { row -> row.genome }
            [ meta, fasta, chimeric ]
        }

    filtered_bins = ch_gunc
        .filter { _meta, _fasta, chimeric -> !chimeric }
        .map { meta, fasta, _chimeric -> [ meta, fasta ] }

    // names of genomes GUNC flagged as chimeric (file is empty if there are none)
    gunc_report = ch_gunc
        .flatMap { _meta, _fasta, chimeric -> chimeric }
        .toSortedList()
        .map { genomes -> genomes.collect { genome -> "${genome}\n" }.join('') }
        .collectFile(
            name: "${params.ena_assembly_study_accession}_gunc_contamination_report.txt",
            storeDir: "${params.outdir}/${params.subdir_proks}/${params.subdir_stats}"
        )

    emit:
    bins                = filtered_bins                                // channel: [ val(meta), path(bin.fa) ]
    contamination_stats = DETECT_CONTAMINATION.out.contamination_stats // channel: [ val(meta), path(contamination_contigs.txt), path(cont-stats.tsv) ]
    gunc_report         = gunc_report                                  // channel: [ path(gunc_contamination_report.txt) ]
}
