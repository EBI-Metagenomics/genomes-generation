/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { EUKCC_MERGE as EUKCC_MERGE_CONCOCT          } from '../subworkflows/local/eukcc_merge_bins/main'
include { EUKCC_MERGE as EUKCC_MERGE_METABAT          } from '../subworkflows/local/eukcc_merge_bins/main'
include { EUKARYOTIC_GENOME_EVALUATION               } from '../subworkflows/local/eukaryotic_genome_evaluation/main'
include { TAXONOMY_ASSIGNMENT                        } from '../subworkflows/local/taxonomy_assignment/main'
include { RNA_DETECTION                              } from '../subworkflows/local/rna_detection/main'

include { genomeId; genomeMetadataHeader; genomeMetadataLine; isMediumQuality; isNotAssigned; parseCoverageFiles; parseDrepClusters; parseRnaDecision; qualityCsvLine; withMagTaxonomy } from '../subworkflows/local/utils_genome_evaluation'
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    MODULES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { COVERAGE_RECYCLER as COVERAGE_RECYCLER_EUK } from '../modules/local/coverage_recycler'
include { DREP_DEREPLICATE as DREP_DEREPLICATE_RUNS  } from '../modules/nf-core/drep/dereplicate/main'
include { DREP_DEREPLICATE as DREP_DEREPLICATE_MAGS  } from '../modules/nf-core/drep/dereplicate/main'
include { PIGZ as COMPRESS_MAGS                      } from '../modules/nf-core/pigz/compress'
include { PIGZ as COMPRESS_BINS                      } from '../modules/nf-core/pigz/compress'

/*
    ~~~~~~~~~~~~~~~~~~~~~~~~
    Eukaryotes workflow
    ~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow EUK_MAGS_GENERATION {

    take:

    input_data

    main:

    ch_versions = Channel.empty()
    ch_log      = Channel.empty()

    input_data
        .multiMap { meta, assemblies, reads, concoct, metabat, depth -> 
            concoct_input: [meta, assemblies, reads, concoct, depth]
            metabat_input: [meta, assemblies, reads, metabat, depth]
        }
        .set { input }

    /*
    * LINKTABLE and EUKCC for euk bin refinement for CONCOCT bins
    * input: tuple( meta, assembly_file, [raw_reads], bins, depths )
    */
    EUKCC_MERGE_CONCOCT(
        input.concoct_input
    )
    ch_versions = ch_versions.mix( EUKCC_MERGE_CONCOCT.out.versions )

    /*
    * LINKTABLE and EUKCC for euk bin refinement for METABAT bins
    * input: tuple( meta, assembly_file, [raw_reads], bins, depths )
    */
    EUKCC_MERGE_METABAT(
        input.metabat_input
    )
    ch_versions = ch_versions.mix( EUKCC_MERGE_METABAT.out.versions )

    /*
    * --- quality values from EukCC (run in EUKCC_MERGE), kept in meta ---
    * meta: id (bin name), sample_id, domain, completeness, contamination, stats_generation_software
    */
    eukcc_software = EUKCC_MERGE_CONCOCT.out.versions_eukcc
        .mix( EUKCC_MERGE_METABAT.out.versions_eukcc )
        .map { _process, tool, version -> "${tool}_v${version}" }
        .first()

    // per run: { bin file name: [ completeness, contamination ] }
    eukcc_quality = EUKCC_MERGE_CONCOCT.out.eukcc_csv
        .join( EUKCC_MERGE_METABAT.out.eukcc_csv )
        .map { meta, concoct_csv, metabat_csv -> [ meta, parseEukccTables([ concoct_csv, metabat_csv ]) ] }

    // per run: all concoct, metabat and merged bins
    eukcc_bins = input.concoct_input.map{meta, _assemblies, _reads, concoct, _depth -> [meta, concoct]}
        .join( input.metabat_input.map{meta, _assemblies, _reads, metabat, _depth -> [meta, metabat]} )
        .join( EUKCC_MERGE_CONCOCT.out.eukcc_merged_bins )
        .join( EUKCC_MERGE_METABAT.out.eukcc_merged_bins )
        .map { meta, concoct, metabat, eukcc_concoct, eukcc_metabat ->
            // Collect all files from all folders
            def all_files = []
            [concoct, metabat, eukcc_concoct, eukcc_metabat].each { folder ->
                if (folder) {
                    def folder_file = file(folder)
                    if (folder_file.exists()) {
                        if (folder_file.isDirectory()) {
                            folder_file.listFiles()?.each { bin_file ->
                                if (bin_file.isFile()) all_files.add(bin_file)
                            }
                        } else {
                            all_files.add(folder_file)
                        }
                    }
                }
            }
            [meta, all_files]
        }

    // per run: [ meta, number of bins, [ [ genome_meta, fasta ], ... ] ]
    // bins EukCC could not estimate (NA) have no quality and are left out
    euk_genomes_by_run = eukcc_bins
        .join( eukcc_quality )
        .combine( eukcc_software )
        .map { meta, bins, quality, software ->
            def genomes = bins
                .findAll { bin -> quality.containsKey(bin.name) }
                .collect { bin ->
                    def genome_meta = meta + [
                        id                        : genomeId(bin),
                        sample_id                 : meta.id,
                        domain                    : 'euk',
                        completeness              : quality[bin.name][0],
                        contamination             : quality[bin.name][1],
                        stats_generation_software : software
                    ]
                    [ genome_meta, bin ]
                }
            [ meta, bins.size(), genomes ]
        }

    if ( params.publish_all ) {
        euk_genomes_by_run
            .flatMap { _meta, _n_bins, genomes -> genomes.collect { genome -> qualityCsvLine(genome[0], genome[1], false) } }
            .collectFile( name: "${params.ena_assembly_study_accession}_eukcc_before_filter_and_dedup.csv", newLine: true, sort: true,
                          seed: 'genome,completeness,contamination',
                          storeDir: "${params.outdir}/${params.subdir_euks}/${params.subdir_stats}" )
    }

    /* -- qs50: completeness >= 50 and contamination <= 5 -- */
    euk_qs50_by_run = euk_genomes_by_run
        .map { meta, n_bins, genomes -> [ meta, n_bins, genomes.findAll { genome -> isMediumQuality(genome[0]) } ] }

    // progress log (read by logging_stats.py)
    ch_filter_log = euk_qs50_by_run
        .map { meta, n_bins, qs50 ->
            "${meta.id}\tGGP:EUK_MAGS_GENERATION:FILTER_QUALITY\n    input_bins: ${n_bins}, filtered_bins: ${qs50.size() >= 2 ? qs50.size() : 0}\n"
        }

    // dRep needs at least 2 genomes per run
    euk_qs50_for_drep = euk_qs50_by_run.filter { _meta, _n_bins, qs50 -> qs50.size() >= 2 }

    // dRep --genomeInfo per run: <run>_drep_quality.csv
    drep_runs_quality = euk_qs50_for_drep
        .flatMap { meta, _n_bins, qs50 ->
            qs50.collect { genome -> [ "${meta.id}_drep_quality.csv", qualityCsvLine(genome[0], genome[1], false) ] }
        }
        .collectFile( newLine: true, sort: true, seed: 'genome,completeness,contamination' )
        .map { csv -> [ csv.name - '_drep_quality.csv', csv ] }

    /* -- Dereplicate per-run -- //
    // input: tuple (meta, genomes/*, quality_file)
    */
    DREP_DEREPLICATE_RUNS(
        euk_qs50_for_drep
            .map { meta, _n_bins, qs50 -> [ meta.id, meta, qs50.collect { genome -> genome[1] } ] }
            .join( drep_runs_quality, failOnMismatch: true )
            .map { _id, meta, fastas, quality_csv -> [ meta, fastas, quality_csv ] },
        [[id:''], []]   // No previous dRep work directory
    )
    ch_versions = ch_versions.mix(DREP_DEREPLICATE_RUNS.out.versions)

    // per-run dereplicated genomes with their meta: [ meta, fasta ]
    euk_meta_by_name = euk_qs50_for_drep
        .flatMap { _meta, _n_bins, qs50 -> qs50.collect { genome -> [ genome[1].name, genome[0] ] } }
    euk_runs_dereplicated = DREP_DEREPLICATE_RUNS.out.fastas
        .flatMap { _meta, fastas -> [ fastas ].flatten().collect { fasta -> [ fasta.name, fasta ] } }
        .join( euk_meta_by_name )
        .map { _name, fasta, meta -> [ meta, fasta ] }

    bins = euk_runs_dereplicated.map { _meta, fasta -> fasta }.collect()

    /* -- Aggregate quality file for all runs -- */
    aggregated_quality = euk_runs_dereplicated
        .map { meta, fasta -> qualityCsvLine(meta, fasta, false) }
        .collectFile( name: 'aggregated_euk_quality.csv', newLine: true, sort: true, seed: 'genome,completeness,contamination' )
        .map { quality_csv -> [ [ id: 'aggregated' ], quality_csv ] }

    /* -- Dereplicate all MAGs in a study -- */
    DREP_DEREPLICATE_MAGS(
        bins.map{ agg_genomes -> [[id: "aggregated"], agg_genomes]}
            .join( aggregated_quality ), 
        [[id:''], []]   // No previous dRep work directory
    )
    ch_versions = ch_versions.mix( DREP_DEREPLICATE_MAGS.out.versions)

    /* -- coverage generation -- */
    depth_file = input.concoct_input
        .map{_meta, _assemblies, _reads, _metabat, depth -> depth}
        .collectFile(name: "euks_depth.txt.gz")
    COVERAGE_RECYCLER_EUK(
        bins.map{ all_bins -> [[id: "aggregated"], all_bins]},
        depth_file
    )
    ch_versions = ch_versions.mix( COVERAGE_RECYCLER_EUK.out.versions)

    /*
    * -- Genome evaluation of per-run dereplicated bins --
    * eukaryotic_completeness_tool = eukcc: EukCC values from bin refinement are final, nothing is run
    * eukaryotic_completeness_tool = busco: BUSCO completeness, EukCC contamination is kept
    */
    euk_evaluation_input = euk_runs_dereplicated
        .branch { meta, _fasta ->
            evaluate: params.eukaryotic_completeness_tool == 'busco' || isNotAssigned(meta.completeness) || isNotAssigned(meta.contamination)
            done:     true
        }

    EUKARYOTIC_GENOME_EVALUATION(
        euk_evaluation_input.evaluate,
        params.busco_db_lineage,
        params.busco_db,
        params.busco_clean,
        params.eukaryotic_completeness_tool,
        params.eukcc_db
    )

    // genomes without a BUSCO result keep their EukCC values
    euk_genomes = euk_evaluation_input.evaluate
        .join(
            EUKARYOTIC_GENOME_EVALUATION.out.stats
                .map { meta, completeness, contamination, software -> [ meta, [ completeness, contamination, software ] ] },
            remainder: true
        )
        .map { meta, fasta, values ->
            def new_meta = values == null
                ? meta
                : meta + [ completeness: values[0], contamination: values[1], stats_generation_software: values[2] ]
            [ new_meta, fasta ]
        }
        .mix( euk_evaluation_input.done )

    euk_genomes
        .map { meta, fasta -> qualityCsvLine(meta, fasta, true) }
        .collectFile( name: "${params.ena_assembly_study_accession}_eukcc_bins_quality_filtered.csv", newLine: true, sort: true,
                      seed: 'genome,completeness,contamination,stats_generation_software',
                      storeDir: "${params.outdir}/${params.subdir_euks}/${params.subdir_stats}" )

    // coverage of the per-run dereplicated bins, kept in meta.genome_coverage
    euk_genomes_coverage = euk_genomes
        .combine( COVERAGE_RECYCLER_EUK.out.mag_coverage.map { _meta, coverage_files -> parseCoverageFiles(coverage_files) } )
        .map { meta, fasta, coverage -> [ meta + [ genome_coverage: coverage[fasta.name] ], fasta ] }

    /* --  dRep cluster representative of every genome: meta.drep_representative (file name) -- */
    euk_genomes_clustered = euk_genomes_coverage
        .combine( DREP_DEREPLICATE_MAGS.out.summary_tables.map { _meta, tables -> parseDrepClusters([ tables ].flatten()) } )
        .map { meta, fasta, clusters -> [ meta + [ drep_representative: clusters[fasta.name] ], fasta ] }

    // MAGs: the cluster representatives
    euk_mags_input = euk_genomes_clustered
        .filter { meta, fasta -> meta.drep_representative == fasta.name }

    /* --  Taxonomy of MAGs (catpack) -- */
    TAXONOMY_ASSIGNMENT(
        euk_mags_input,
        'catpack',
        params.cat_db,
        null,                   // gtdbtk_db - not used with CAT_pack,
        null,
        null
    )

    euk_mags_taxonomy = TAXONOMY_ASSIGNMENT.out.lineage
        .join( euk_mags_input, failOnMismatch: true )
        .map { meta, lineage, fasta -> [ meta + [ NCBI_lineage: lineage, domain: meta.domain ?: domainFromLineage(lineage) ], fasta ] }

    /* --  tRNA and rRNA of MAGs -- */
    RNA_DETECTION(
        euk_mags_taxonomy,
        params.trna_limit,
        params.rrna_limit
    )

    euk_mags = euk_mags_taxonomy
        .join( RNA_DETECTION.out.rna_detected, failOnMismatch: true )
        .map { meta, fasta, rna_decision -> [ meta + [ RNA_presence: parseRnaDecision(rna_decision) ], fasta ] }

    // all genomes: MAGs keep their values, other cluster members get lineage and domain of their MAG
    euk_genomes_annotated = euk_genomes_clustered
        .combine( euk_mags.map { meta, fasta -> [ fasta.name, meta ] }.toList().map { mags -> mags.collectEntries() } )
        .map { meta, fasta, mags -> [ withMagTaxonomy(meta, fasta, mags), fasta ] }

    // meta: completeness, contamination, stats_generation_software, genome_coverage, drep_representative,
    //       NCBI_lineage (taxids), domain (euk), RNA_presence (MAGs)

    euk_metadata = euk_genomes_annotated
        .map { meta, fasta -> genomeMetadataLine(meta, fasta) }
        .collectFile( name: "${params.ena_assembly_study_accession}_euk_genomes_metadata.tsv", newLine: true, sort: true,
                      seed: genomeMetadataHeader(),
                      storeDir: "${params.outdir}/${params.subdir_euks}/${params.subdir_stats}" )

    dereplicated_genomes = DREP_DEREPLICATE_MAGS.out.fastas.map { _meta, drep_genomes -> drep_genomes }.flatten()

    /* --  Compress MAGs and publish -- */
    COMPRESS_MAGS(
        dereplicated_genomes
    )

    COMPRESS_BINS(
        bins.flatten()
    )
    ch_versions = ch_versions.mix( COMPRESS_BINS.out.versions )

    /* --  Collect custom logging -- */
    ch_log = ch_log.mix( EUKCC_MERGE_METABAT.out.progress_log )
    ch_log = ch_log.mix( EUKCC_MERGE_CONCOCT.out.progress_log )
    ch_log = ch_log.mix( ch_filter_log )
    ch_log = ch_log.mix( DREP_DEREPLICATE_RUNS.out.progress_log )
    ch_log = ch_log.mix( DREP_DEREPLICATE_MAGS.out.progress_log )

    emit:
    mags_fastas               = COMPRESS_MAGS.out.compressed.collect()
    bins_fastas               = COMPRESS_BINS.out.compressed.collect()
    metadata                  = euk_metadata                               // TSV of meta values of all genomes
    genomes                   = euk_genomes_annotated                      // channel: [ val(meta), path(fasta) ] per-run dereplicated bins, values in meta
    mags                      = euk_mags                                   // channel: [ val(meta), path(fasta) ] MAGs (dRep representatives), values in meta
    versions                  = ch_versions
    progress_log              = ch_log
    // for multiqc
    samtools_idxstats_metabat = EUKCC_MERGE_METABAT.out.samtools_idxstats
    samtools_idxstats_concoct = EUKCC_MERGE_CONCOCT.out.samtools_idxstats
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Read EukCC eukcc.tsv tables (bin, completeness, contamination, ...) into
// { bin file name: [ completeness, contamination ] }. Bins with NA values are left out.
//
def parseEukccTables(tables) {
    def quality = [:]
    tables.each { table ->
        table.readLines().each { line ->
            def cols = line.split('\t')
            if ( cols.size() >= 3 && !line.contains('completeness') && !isNotAssigned(cols[1]) && !isNotAssigned(cols[2]) ) {
                quality[cols[0]] = [ cols[1], cols[2] ]
            }
        }
    }
    return quality
}
