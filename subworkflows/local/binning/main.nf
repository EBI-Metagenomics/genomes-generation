/*
 * Binning with CONCOCT, MetaBAT2 and MaxBin2
 *
 * Results already given in the samplesheet are reused: each tool (and the depth file)
 * only runs for samples that do not have its result yet.
 *
 * Reads are mapped once per sample by FEATURED_ALIGNMENT, which also produces
 * the MetaBAT2 depth file and the CONCOCT coverage table / cut-up contigs in the
 * same task (the BAM is never published or staged again, which keeps disk and
 * memory usage low). The CONCOCT part of nf-core/fasta_binning_concoct is
 * patched to take these pre-computed inputs instead of a BAM.
 *
 * All processes report their versions on the `versions` topic.
 */
include { GUNZIP as GUNZIP_ASSEMBLY   } from '../../../modules/nf-core/gunzip/main'
include { BWAMEM2_INDEX               } from '../../../modules/nf-core/bwamem2/index/main'
include { METABAT2_METABAT2           } from '../../../modules/nf-core/metabat2/metabat2/main'
include { MAXBIN2                     } from '../../../modules/nf-core/maxbin2/main'

include { FEATURED_ALIGNMENT          } from '../../../modules/local/binning_alignment/main'
include { CONVERT_DEPTHS_FOR_MAXBIN2  } from '../../../modules/local/convert_depths_for_maxbin2/main'

include { FASTA_BINNING_CONCOCT       } from '../../nf-core/fasta_binning_concoct/main'


workflow BINNING {

    take:
    assembly_and_reads  // channel: [ val(meta), path(assembly), [ reads ] ]
    existing_concoct    // channel: [ val(meta), path(bins_dir) ] or null - CONCOCT bins from the samplesheet
    existing_metabat    // channel: [ val(meta), path(bins_dir) ] or null - MetaBAT2 bins from the samplesheet
    existing_maxbin     // channel: [ val(meta), path(bins_dir) ] or null - MaxBin2 bins from the samplesheet
    existing_depth      // channel: [ val(meta), path(depth) ] or null    - depth files from the samplesheet

    main:

    /*
    * --- results from the samplesheet, for samples that are binned ---
    */
    samples = assembly_and_reads.map { meta, _assembly, _reads -> [ meta ] }

    concoct_from_samplesheet = existing_concoct.filter { entry -> entry != null }.join( samples )
    metabat_from_samplesheet = existing_metabat.filter { entry -> entry != null }.join( samples )
    maxbin_from_samplesheet  = existing_maxbin.filter  { entry -> entry != null }.join( samples )
    depth_from_samplesheet   = existing_depth.filter   { entry -> entry != null }.join( samples )

    // which tools still have to run for each sample
    samples_to_run = assembly_and_reads
        .join( concoct_from_samplesheet, remainder: true )
        .join( metabat_from_samplesheet, remainder: true )
        .join( maxbin_from_samplesheet,  remainder: true )
        .join( depth_from_samplesheet,   remainder: true )
        .multiMap { meta, assembly, reads, concoct, metabat, maxbin, depth ->
            concoct: [ meta, assembly, reads, concoct == null ]
            metabat: [ meta, assembly, reads, metabat == null ]
            maxbin:  [ meta, assembly, reads, maxbin  == null ]
            depth:   [ meta, assembly, reads, depth   == null ]
        }

    input_concoct = samples_to_run.concoct.filter { _meta, _assembly, _reads, run -> run }.map { meta, assembly, reads, _run -> [ meta, assembly, reads ] }
    input_metabat = samples_to_run.metabat.filter { _meta, _assembly, _reads, run -> run }.map { meta, assembly, reads, _run -> [ meta, assembly, reads ] }
    input_maxbin  = samples_to_run.maxbin.filter  { _meta, _assembly, _reads, run -> run }.map { meta, assembly, reads, _run -> [ meta, assembly, reads ] }
    input_depth   = samples_to_run.depth.filter   { _meta, _assembly, _reads, run -> run }.map { meta, assembly, reads, _run -> [ meta, assembly, reads ] }

    // Every sample that needs any binning tool is aligned exactly once
    all_binning_samples = input_concoct
        .mix(input_metabat, input_maxbin, input_depth)
        .unique { meta, _assembly, _reads -> meta.id }

    /*
    * --- index assembly and map reads ---
    * FEATURED_ALIGNMENT( get_depth, get_concoct_table, bed )
    * output: depth        - jgi_summarize_bam_contig_depths
    *         concoct_data - concoct_coverage_table.py TSV + cut_up_fasta.py FASTA
    */
    all_assemblies = all_binning_samples.map { meta, assembly, _reads -> [ meta, assembly ] }

    BWAMEM2_INDEX(
        all_assemblies,
        []  // index directory name: default 'bwamem2'
    )

    FEATURED_ALIGNMENT(
        all_binning_samples
            .map { meta, _assembly, reads -> [ meta, reads ] }
            .join( all_assemblies )
            .join( BWAMEM2_INDEX.out.index ),
        true,
        true,
        true
    )

    /*
    * --- binning with CONCOCT ---
    * CONCOCT -> merge cut-up clustering -> extract fasta bins
    */
    concoct_assemblies = input_concoct.map { meta, assembly, _reads -> [ meta, assembly ] }

    // extract_fasta_bins.py needs an uncompressed assembly
    GUNZIP_ASSEMBLY( concoct_assemblies )

    FASTA_BINNING_CONCOCT(
        GUNZIP_ASSEMBLY.out.gunzip,
        FEATURED_ALIGNMENT.out.concoct_data
            .join( concoct_assemblies )
            .map { meta, tsv, cutup_fasta, _assembly -> [ meta, tsv, cutup_fasta ] }
    )

    /*
    * --- binning with MetaBAT2 ---
    */
    METABAT2_METABAT2(
        input_metabat
            .map { meta, assembly, _reads -> [ meta, assembly ] }
            .join( FEATURED_ALIGNMENT.out.depth )
    )

    /*
    * --- binning with MaxBin2 ---
    * only used for prokaryotic MAGs
    */
    maxbin_bins = channel.empty()

    if ( !params.skip_prok ) {
        // convert MetaBAT2 depth file to MaxBin2 abundance format
        CONVERT_DEPTHS_FOR_MAXBIN2(
            input_maxbin
                .map { meta, assembly, _reads -> [ meta, assembly ] }
                .join( FEATURED_ALIGNMENT.out.depth )
        )

        // reads are not passed: MaxBin2 uses the pre-computed abundance instead
        MAXBIN2(
            CONVERT_DEPTHS_FOR_MAXBIN2.out.output.map { meta, assembly, depth -> [ meta, assembly, [], depth ] }
        )  // output can be an empty folder

        maxbin_bins = MAXBIN2.out.fastas_dir
    }

    // FEATURED_ALIGNMENT writes a depth file for every aligned sample: keep the samplesheet one if given
    new_depth = FEATURED_ALIGNMENT.out.depth
        .join( input_depth.map { meta, _assembly, _reads -> [ meta ] } )

    emit:
    concoct_bins = concoct_from_samplesheet.mix( FASTA_BINNING_CONCOCT.out.bins )   // channel: [ val(meta), path(concoct bins dir) ]
    metabat_bins = metabat_from_samplesheet.mix( METABAT2_METABAT2.out.fastas_dir ) // channel: [ val(meta), path(metabat bins dir) ]
    maxbin_bins  = maxbin_from_samplesheet.mix( maxbin_bins )                       // channel: [ val(meta), path(maxbin bins dir) ]
    jgi_depth    = depth_from_samplesheet.mix( new_depth )                          // channel: [ val(meta), path(depth.txt.gz) ]
}
