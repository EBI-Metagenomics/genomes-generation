/*
 * Prepare assemblies and reads for binning
 *
 * 1. FastQC of the raw reads
 * 2. Input preprocessing (skipped with --skip_preprocessing_input):
 *    MODIFY_CONTIGS         - '.' -> '_' in contig names
 *    CHECK_AND_MODIFY_READS - run accession -> assembly accession in read names, sanity check
 * 3. fastp trimming of single-end and paired-end reads (pairs merged with --merge_pairs)
 * 4. Decontamination: removal of reads mapping to params.ref_genome with bwa-mem2
 *    (skipped with --skip_decontamination)
 * 5. FastQC of the decontaminated reads
 */

include { CHECK_AND_MODIFY_READS               } from '../../../modules/local/check_and_modify_reads/main'
include { MODIFY_CONTIGS                       } from '../../../modules/local/modify_contigs/main'
include { DECONTAMINATION_ALIGNMENT            } from '../../../modules/local/decontamination_alignment/main'

include { FASTQC as FASTQC_RAW                 } from '../../../modules/nf-core/fastqc/main'
include { FASTQC as FASTQC_DECONTAMINATED      } from '../../../modules/nf-core/fastqc/main'
include { FASTP as FASTP_SINGLE                } from '../../../modules/nf-core/fastp/main'
include { FASTP as FASTP_PAIRED                } from '../../../modules/nf-core/fastp/main'


workflow PREPROCESS_INPUT {

    take:
    assembly_and_reads  // channel: [ val(meta), path(assembly), [ path(reads) ] ]
    ref_genome          // val: reference genome FASTA, its bwa-mem2 index is in <ref_genome dir>/bwa-mem2/

    main:

    ch_versions = channel.empty()

    raw_reads      = assembly_and_reads.map { meta, _assembly, reads -> [ meta, reads ] }
    raw_assemblies = assembly_and_reads.map { meta, assembly, _reads -> [ meta, assembly ] }

    /*
    * --- quality of the raw reads ---
    */
    FASTQC_RAW( raw_reads )
    ch_versions = ch_versions.mix( FASTQC_RAW.out.versions )

    /*
    * --- input preprocessing: contig and read names ---
    */
    preprocessed = assembly_and_reads

    if ( !params.skip_preprocessing_input ) {
        MODIFY_CONTIGS( raw_assemblies )

        CHECK_AND_MODIFY_READS( raw_reads )
        ch_versions = ch_versions.mix( CHECK_AND_MODIFY_READS.out.versions.first() )

        // single-end reads come as one path: wrap in a list, as fastp expects for all reads
        modified_reads = CHECK_AND_MODIFY_READS.out.modified_reads
            .map { meta, reads -> [ meta, meta.single_end ? [ reads ] : reads ] }

        preprocessed = MODIFY_CONTIGS.out.underscore_contigs.join( modified_reads )
    }

    assemblies = preprocessed.map { meta, assembly, _reads -> [ meta, assembly ] }

    /*
    * --- trimming with fastp ---
    */
    fastp_input = preprocessed
        .map { meta, _assembly, reads -> [ meta, reads ] }
        .branch { meta, _reads ->
            single: meta.single_end
            paired: true
        }

    // no adapter sequences are given (second input)
    FASTP_SINGLE( fastp_input.single, [], false, false )
    FASTP_PAIRED( fastp_input.paired, [], false, params.merge_pairs )  // last input: merge pairs
    ch_versions = ch_versions.mix( FASTP_SINGLE.out.versions.first() )
    ch_versions = ch_versions.mix( FASTP_PAIRED.out.versions.first() )

    trimmed_reads = FASTP_SINGLE.out.reads
        .mix( params.merge_pairs ? FASTP_PAIRED.out.reads_merged : FASTP_PAIRED.out.reads )

    /*
    * --- decontamination with bwa-mem2 ---
    */
    decontaminated_reads = trimmed_reads

    if ( !params.skip_decontamination ) {
        reference_genome       = file(ref_genome, checkIfExists: true)
        reference_genome_index = file("${reference_genome.parent}/bwa-mem2/*")

        DECONTAMINATION_ALIGNMENT(
            trimmed_reads.map { meta, reads -> [ meta, reads, reference_genome, reference_genome_index ] }
        )
        ch_versions = ch_versions.mix( DECONTAMINATION_ALIGNMENT.out.versions )

        decontaminated_reads = DECONTAMINATION_ALIGNMENT.out.reads
    }

    /*
    * --- quality of the decontaminated reads ---
    */
    FASTQC_DECONTAMINATED( decontaminated_reads )
    ch_versions = ch_versions.mix( FASTQC_DECONTAMINATED.out.versions )

    emit:
    assembly_and_reads = assemblies.join( decontaminated_reads )  // channel: [ val(meta), path(assembly), [ path(reads) ] ] - samples with reads left after QC
    assemblies         = assemblies                               // channel: [ val(meta), path(assembly) ] - all samples
    fastp_json         = FASTP_SINGLE.out.json.mix( FASTP_PAIRED.out.json ) // channel: [ val(meta), path(json) ] - for MultiQC
    fastqc_raw         = FASTQC_RAW.out.zip                       // channel: [ val(meta), path(zip) ] - for MultiQC
    fastqc_decontaminated = FASTQC_DECONTAMINATED.out.zip         // channel: [ val(meta), path(zip) ] - for MultiQC
    versions           = ch_versions                              // channel: [ path(versions.yml) ]
}
