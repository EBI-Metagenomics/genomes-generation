/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { CLEAN_AND_FILTER_BINS              } from '../subworkflows/local/clean_and_filter_bins/main'
include { PROKARYOTIC_GENOME_EVALUATION      } from '../subworkflows/local/prokaryotic_genome_evaluation/main'
include { TAXONOMY_ASSIGNMENT                } from '../subworkflows/local/taxonomy_assignment/main'
include { RNA_DETECTION                      } from '../subworkflows/local/rna_detection/main'

include { domainFromLineage; genomeMetadataHeader; genomeMetadataLine; isMediumQuality; parseCoverageFiles; parseDrepClusters; parseRnaDecision; qualityCsvLine; withMagTaxonomy } from '../subworkflows/local/utils_genome_evaluation'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BINETTE                    } from '../modules/nf-core/binette/main'
include { DREP_DEREPLICATE           } from '../modules/nf-core/drep/dereplicate/main'
include { PIGZ as COMPRESS_MAGS      } from '../modules/nf-core/pigz/compress'
include { PIGZ as COMPRESS_BINS      } from '../modules/nf-core/pigz/compress'
include { COVERAGE_RECYCLER          } from '../modules/local/coverage_recycler/main'

/*
    ~~~~~~~~~~~~~~~~~~~~~~~~
    Prokaryotes workflow
    ~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow PROK_MAGS_GENERATION {

    take:

    collected_binners_assembly_and_depth // tuple( meta, concoct, maxbin, metabat, assembly_fasta, depth_file ), missing binner results are null

    main:

    ch_versions = Channel.empty()

    all_metabat_depths = collected_binners_assembly_and_depth.map { _meta, _concoct, _metabat, _maxbin, _assembly_fasta, depth_file -> depth_file }.collect()

    /* --  Bins refinement -- */
    ch_binette_input = collected_binners_assembly_and_depth.map { meta, concoct_bins, maxbin_bins, metabat_bins, assembly, _depth ->
        // Filter out null/empty and check if directories contain files
        def valid_bins = [concoct_bins, maxbin_bins, metabat_bins].findAll { bin_dir ->
            if (bin_dir == null || bin_dir == []) {
                return false
            }
            // Check if directory exists and contains files
            def dir_path = file(bin_dir)
            return dir_path.exists() && dir_path.isDirectory() && dir_path.list().length > 0
        }

        // Only proceed if we have at least one valid bin directory
        if (valid_bins.size() > 0) {
            return [
                meta,
                [],            // contig2bin tables (not used: bins are given as folders)
                valid_bins,    // bin folders of each binner
                assembly,
                []             // predicted proteins (optional)
            ]
        } else {
            // Return null to filter out this sample entirely
            return null
        }
    }.filter { entry -> entry != null }

    BINETTE(
        ch_binette_input,
        [ [ id: 'checkm2_db' ], file(params.checkm2_db, checkIfExists: true) ]
    )

    // progress log: number of bins per binner and after refinement (read by logging_stats.py)
    // samples without refined bins have final_bins = null
    ch_binette_log = ch_binette_input
        .join( BINETTE.out.final_bins, remainder: true )
        .map { meta, _contig2bin, bin_dirs, _assembly, _proteins, final_bins ->
            def binner_counts = bin_dirs.withIndex().collect { bin_dir, i -> "binner${i + 1}: ${file(bin_dir).list().length}" }
            def refined = final_bins ? [ final_bins ].flatten().size() : 0
            "${meta.id}\tGGP:PROK_MAGS_GENERATION:BINETTE\n    ${binner_counts.join(', ')}, refined: ${refined}\n"
        }

    /* --  Decontaminate bins -- */
    CLEAN_AND_FILTER_BINS(
        BINETTE.out.final_bins
    )

    /* --  Completeness and contamination of every cleaned bin (CheckM2) -- */
    PROKARYOTIC_GENOME_EVALUATION(
        CLEAN_AND_FILTER_BINS.out.bins,
        params.checkm2_db,              // downloaded with checkm2_db_download_id if not set
        params.checkm2_db_download_id
    )

    // quality values are kept in meta: completeness, contamination, stats_generation_software
    prok_genomes = PROKARYOTIC_GENOME_EVALUATION.out.stats
        .join( CLEAN_AND_FILTER_BINS.out.bins, failOnMismatch: true )
        .map { meta, completeness, contamination, software, fasta ->
            [ meta + [ completeness: completeness, contamination: contamination, stats_generation_software: software ], fasta ]
        }

    /* --  Keep medium quality genomes: completeness >= 50 and contamination <= 5 -- */
    prok_genomes_qs50 = prok_genomes.filter { meta, _fasta -> isMediumQuality(meta) }

    // dRep needs at least 2 genomes: with fewer, no prokaryotic MAGs/bins are produced
    prok_genomes_qs50_list = prok_genomes_qs50
        .toList()
        .filter { genomes -> genomes.size() >= 2 }

    all_bins = prok_genomes_qs50_list
        .map { genomes -> [ [ id: 'aggregated' ], genomes.collect { genome -> genome[1] } ] }

    // dRep --genomeInfo: genome,completeness,contamination
    prok_drep_quality = prok_genomes_qs50_list
        .flatMap { genomes -> genomes.collect { genome -> qualityCsvLine(genome[0], genome[1], false) } }
        .collectFile( name: 'prok_drep_quality.csv', newLine: true, sort: true,
                      seed: 'genome,completeness,contamination' )

    if ( params.publish_all ) {
        prok_genomes
            .map { meta, fasta -> qualityCsvLine(meta, fasta, true) }
            .collectFile( name: "${params.ena_assembly_study_accession}_checkm2_all_bins.csv", newLine: true, sort: true,
                          seed: 'genome,completeness,contamination,stats_generation_software',
                          storeDir: "${params.outdir}/${params.subdir_proks}/${params.subdir_stats}" )
    }

    // progress log (read by logging_stats.py)
    ch_quality_log = prok_genomes.count()
        .combine( prok_genomes_qs50.count() )
        .flatMap { n_bins, n_qs50 ->
            [
                "aggregated\tGGP:PROK_MAGS_GENERATION:CHECKM2\n    bins_folder: ${n_bins}, filtered: ${n_qs50}\n",
                "aggregated\tGGP:PROK_MAGS_GENERATION:FILTER_QUALITY\n    input_bins: ${n_bins}, filtered_bins: ${n_qs50 >= 2 ? n_qs50 : 0}\n"
            ]
        }

    /* --  Dereplicate and filter good quality bins -- */
    DREP_DEREPLICATE (
        all_bins.combine( prok_drep_quality ),
        [[id:''], []]   // No previous dRep work directory
    )
    ch_versions = ch_versions.mix( DREP_DEREPLICATE.out.versions )

    /* --  Coverage of all qs50 bins from the MetaBAT2 depth files, kept in meta.genome_coverage -- */
    COVERAGE_RECYCLER (
        all_bins,
        all_metabat_depths
    )
    ch_versions = ch_versions.mix( COVERAGE_RECYCLER.out.versions.first() )

    prok_genomes_coverage = prok_genomes_qs50_list
        .flatMap { genomes -> genomes }
        .combine( COVERAGE_RECYCLER.out.mag_coverage.map { _meta, coverage_files -> parseCoverageFiles(coverage_files) } )
        .map { meta, fasta, coverage -> [ meta + [ genome_coverage: coverage[fasta.name] ], fasta ] }

    /* --  dRep cluster representative of every genome: meta.drep_representative (file name) -- */
    prok_genomes_clustered = prok_genomes_coverage
        .combine( DREP_DEREPLICATE.out.summary_tables.map { _meta, tables -> parseDrepClusters([ tables ].flatten()) } )
        .map { meta, fasta, clusters -> [ meta + [ drep_representative: clusters[fasta.name] ], fasta ] }

    // MAGs: the cluster representatives
    prok_mags_input = prok_genomes_clustered
        .filter { meta, fasta -> meta.drep_representative == fasta.name }

    /* --  Taxonomy of MAGs (gtdbtk) -- */
    TAXONOMY_ASSIGNMENT(
        prok_mags_input,
        'gtdbtk',
        null,                   // cat_db - not used with GTDB-Tk,
        params.gtdbtk_db,
        gtdbMetadata(params.gtdbtk_ar53_metadata, params.gtdbtk_db, 'ar53'),
        gtdbMetadata(params.gtdbtk_bac120_metadata, params.gtdbtk_db, 'bac120')
    )

    prok_mags_taxonomy = TAXONOMY_ASSIGNMENT.out.lineage
        .join( prok_mags_input, failOnMismatch: true )
        .map { meta, lineage, fasta -> [ meta + [ NCBI_lineage: lineage, domain: meta.domain ?: domainFromLineage(lineage) ], fasta ] }

    /* --  tRNA and rRNA of MAGs -- */
    RNA_DETECTION(
        prok_mags_taxonomy,
        params.trna_limit,
        params.rrna_limit
    )

    prok_mags = prok_mags_taxonomy
        .join( RNA_DETECTION.out.rna_detected, failOnMismatch: true )
        .map { meta, fasta, rna_decision -> [ meta + [ RNA_presence: parseRnaDecision(rna_decision) ], fasta ] }

    // all genomes: MAGs keep their values, other cluster members get lineage and domain of their MAG
    prok_genomes_annotated = prok_genomes_clustered
        .combine( prok_mags.map { meta, fasta -> [ fasta.name, meta ] }.toList().map { mags -> mags.collectEntries() } )
        .map { meta, fasta, mags -> [ withMagTaxonomy(meta, fasta, mags), fasta ] }

    // meta: completeness, contamination, stats_generation_software, genome_coverage, drep_representative,
    //       NCBI_lineage, domain (bac/arc), RNA_presence (MAGs)

    prok_metadata = prok_genomes_annotated
        .map { meta, fasta -> genomeMetadataLine(meta, fasta) }
        .collectFile( name: "${params.ena_assembly_study_accession}_prok_genomes_metadata.tsv", newLine: true, sort: true,
                      seed: genomeMetadataHeader(),
                      storeDir: "${params.outdir}/${params.subdir_proks}/${params.subdir_stats}" )

    dereplicated_genomes = DREP_DEREPLICATE.out.fastas.map { _meta, bins_list -> bins_list }.flatten()

    /* --  Compress MAGs -- */
    COMPRESS_MAGS (
        dereplicated_genomes
    )

    /* --  Compress bins -- */
    COMPRESS_BINS (
        all_bins.map { _meta, bins -> bins }.flatten()
    )

    /* --  Finalize logging -- */
    ch_log = Channel.empty()
    ch_log = ch_log.mix( ch_binette_log )
    ch_log = ch_log.mix( ch_quality_log )
    ch_log = ch_log.mix( DREP_DEREPLICATE.out.progress_log )

    emit:
    mags_fastas  = COMPRESS_MAGS.out.compressed.collect()
    bins_fastas  = COMPRESS_BINS.out.compressed.collect()
    metadata     = prok_metadata                              // TSV of meta values of all genomes
    genomes      = prok_genomes_annotated                     // channel: [ val(meta), path(fasta) ] qs50 bins, values in meta
    mags         = prok_mags                                  // channel: [ val(meta), path(fasta) ] MAGs (dRep representatives), values in meta
    versions     = ch_versions
    progress_log = ch_log
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// GTDB metadata table for the GTDB -> NCBI conversion: the parameter if set, otherwise
// the <prefix>_metadata_r*.tsv(.gz) file in the GTDB-Tk database directory
//
def gtdbMetadata(metadata, gtdbtk_db, prefix) {
    if ( metadata ) {
        return metadata
    }
    def found = gtdbtk_db ? files("${gtdbtk_db}/${prefix}_metadata_r*.tsv*") : []
    if ( found.size() != 1 ) {
        error("Expected one ${prefix}_metadata_r*.tsv(.gz) in --gtdbtk_db '${gtdbtk_db}', found ${found.size()}. Provide it with --gtdbtk_${prefix}_metadata.")
    }
    return found[0]
}
