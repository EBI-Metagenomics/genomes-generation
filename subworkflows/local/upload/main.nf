//
// Create the genome_uploader table from meta values and upload MAGs or bins to ENA
//

include { CREATE_MANIFESTS_FOR_UPLOAD       } from '../../modules/local/genome_uploader/main'
include { ENA_WEBIN_CLI_WRAPPER as SUBMIT   } from '../../modules/local/ena_webin_cli_wrapper/main'

include { genomeId                    } from './utils_genome_evaluation'


workflow UPLOAD_MAGS {

    // channels of a skipped domain (or with no genomes) can be empty
    take:
    genomes            // channel: [ val(meta), path(fasta) ] MAGs or bins of both domains. meta: sample_id, domain, completeness,
                       //          contamination, stats_generation_software, genome_coverage, NCBI_lineage, RNA_presence
    genome_files       // channel: [ [ path(fasta.gz) ] ] compressed MAGs or bins (published in <outdir>/<domain>/<mags|bins>/)
    assembly_software  // channel: path(tsv) - run accession \t assembler
    mags_or_bins_flag  // val: mags or bins

    main:

    ch_versions = channel.empty()
    upload_dir  = "${params.outdir}/upload/${mags_or_bins_flag}"

    /* --  genome_uploader table: one row per genome, from meta -- */
    genome_rows = genomes
        .combine( assembly_software.map { tsv -> parseAssemblySoftware(tsv) } )
        .branch { meta, _fasta, _software ->
            classified:   meta.NCBI_lineage && !meta.NCBI_lineage.toString().toLowerCase().startsWith('unclassified')
            unclassified: true
        }

    // genomes without taxonomy are not uploaded
    genome_rows.unclassified
        .map { _meta, fasta, _software -> uploadGenomeName(fasta, mags_or_bins_flag) }
        .collectFile( name: 'unclassified_genomes.txt', newLine: true, sort: true, storeDir: upload_dir )

    table_for_upload = genome_rows.classified
        .map { meta, fasta, software -> uploadTableRow(meta, fasta, software, mags_or_bins_flag) }
        .collectFile( name: 'final_table_for_uploader.tsv', newLine: true, sort: true,
                      seed: uploadTableHeader(), storeDir: upload_dir )

    mags = genome_files.flatten().collect()

    /* --  Generate manifests for submission -- */
    CREATE_MANIFESTS_FOR_UPLOAD(
        table_for_upload,
        mags,
        mags_or_bins_flag
    )
    ch_versions = ch_versions.mix( CREATE_MANIFESTS_FOR_UPLOAD.out.versions )

    /* --   combine MAG with corresponding manifest -- */
    // key: genome name, e.g. ERZ123_bin1
    mags_ch = mags.flatten().map { bin -> [ genomeId(bin), bin ] }

    // genome_uploader names manifests <genome>_mag.manifest or <genome>_bin.manifest,
    // with a _<timestamp> suffix on the TEST server (--test_upload)
    manifests_ch = CREATE_MANIFESTS_FOR_UPLOAD.out.manifests.flatten()
        .map { manifest -> [ manifest.name.replaceFirst(/\.manifest$/, '').replaceFirst(/_(mag|bin)(_\d+)?$/, ''), manifest ] }

    // manifests point to the published genome (genome_path): use the genome staged in the task instead
    staged_manifests = mags_ch
        .join( manifests_ch )
        .collectFile { prefix, mag, manifest ->
            [ "${prefix}.manifest", manifest.text.replaceAll(/(?m)^FASTA\t.*$/, java.util.regex.Matcher.quoteReplacement("FASTA\t${mag.name}")) ]
        }
        .map { manifest -> [ manifest.name - ~/\.manifest$/, manifest ] }

    submit_input = mags_ch
        .join( staged_manifests )
        .map { prefix, mag, manifest -> [ [ id: prefix ], mag, manifest ] }

    /* --   Upload MAGs with ena-webin-cli (mgnify-pipelines-toolkit webin_cli_handler) -- */
    SUBMIT(
        submit_input,
        params.test_upload,
        params.webincli_mode,  // submit or validate
        "genome"               // webin-cli context
    )

    // ENA accessions of submitted genomes (none with --webincli_mode validate)
    SUBMIT.out.accessions
        .map { _meta, accessions -> accessions }
        .collectFile( name: 'ena_accessions.tsv', keepHeader: true, skip: 1, sort: true, storeDir: upload_dir )

    n_submitted = SUBMIT.out.accessions
        .map { _meta, accessions -> accessions.readLines().findAll { line -> line.trim() }.size() - 1 }
        .sum()
        .ifEmpty(0)
    n_genomes = submit_input.count()

    n_submitted.view { count -> "✅ Genomes with ENA accessions: ${count}" }
    n_genomes.view { count -> "📊 Genomes given to webin-cli (${params.webincli_mode}): ${count}" }

    // Generate summary report file
    n_submitted
        .combine( n_genomes )
        .map { success_count_value, total_count_value ->
            """ENA Submission Summary Report
            Generated: ${new Date()}
            Mode: ${params.webincli_mode}${params.test_upload ? ' (TEST server)' : ''}
            Genomes with ENA accessions: ${success_count_value}
            Genomes given to webin-cli: ${total_count_value}
            Status: ${params.webincli_mode == 'validate' ? 'VALIDATION ONLY' : (success_count_value == total_count_value ? 'ALL SUBMISSIONS SUCCESSFUL' : 'SOME SUBMISSIONS FAILED')}
            """.stripIndent()
        }
        .collectFile( name: 'ena_submission_summary.txt', storeDir: upload_dir )

    emit:
    table    = table_for_upload  // channel: path(final_table_for_uploader.tsv)
    versions = ch_versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    FUNCTIONS - genome_uploader table (https://github.com/EBI-Metagenomics/genome_uploader)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Assembly software table (run accession \t assembler) as [ run accession: assembler ]
//
def parseAssemblySoftware(tsv) {
    return tsv.readLines()
        .findAll { line -> line.trim() }
        .collectEntries { line ->
            def cols = line.split('\t')
            [ (cols[0].trim()): cols[1].trim() ]
        }
}

def uploadTableHeader() {
    return [
        'genome_name', 'genome_path', 'accessions', 'assembly_software', 'binning_software', 'binning_parameters',
        'stats_generation_software', 'completeness', 'contamination', 'genome_coverage', 'metagenome', 'co-assembly',
        'broad_environment', 'local_environment', 'environmental_medium', 'rRNA_presence', 'NCBI_lineage'
    ].join('\t')
}

//
// Genome alias in ENA: <genome>_mag or <genome>_bin
//
def uploadGenomeName(fasta, genome_type) {
    return "${genomeId(fasta)}_${genome_type == 'mags' ? 'mag' : 'bin'}"
}

//
// Number rounded to 2 decimals, at least one decimal: 80 -> 80.0, 99.987 -> 99.99
//
def uploadNumber(value, column, genome) {
    if ( !value?.toString()?.isNumber() ) {
        error("No ${column} value for genome ${genome}: cannot create the genome_uploader table")
    }
    def number = new BigDecimal(value.toString()).setScale(2, java.math.RoundingMode.HALF_UP).stripTrailingZeros()
    return ( number.scale() < 1 ? number.setScale(1) : number ).toPlainString()
}

def uploadTableRow(meta, fasta, assembly_software, genome_type) {
    def genome = genomeId(fasta)
    def run    = meta.sample_id ?: genome.tokenize('_')[0]
    if ( !assembly_software.containsKey(run) ) {
        error("No assembly software for run ${run} (genome ${genome}) in the assembly software table")
    }
    if ( !meta.stats_generation_software ) {
        error("No stats_generation_software for genome ${genome}: cannot create the genome_uploader table")
    }
    def biomes = params.biomes.toString().split(',').collect { biome -> biome.trim() }
    if ( biomes.size() != 3 ) {
        error("--biomes must have 3 comma-separated values (biome, feature, material), got '${params.biomes}'")
    }
    def domain_dir = meta.domain == 'euk' ? params.subdir_euks : params.subdir_proks
    def type_dir   = genome_type == 'mags' ? params.subdir_mags : params.subdir_bins
    def outdir     = file(params.outdir).toAbsolutePath().normalize()
    return [
        uploadGenomeName(fasta, genome_type),
        "${outdir}/${domain_dir}/${type_dir}/${fasta.name.replaceFirst(/\.gz$/, '')}.gz",
        run,
        assembly_software[run],
        'MGnify-genomes-generation-pipeline_v2.0.0',
        'default',
        meta.stats_generation_software,
        uploadNumber(meta.completeness, 'completeness', genome),
        uploadNumber(meta.contamination, 'contamination', genome),
        uploadNumber(meta.genome_coverage, 'genome_coverage', genome),
        params.metagenome,
        'False',                                 // co-assemblies are not supported
        biomes[0],
        biomes[1],
        biomes[2],
        meta.RNA_presence ? 'True' : 'False',    // only predicted for MAGs, bins are False
        meta.NCBI_lineage
    ].join('\t')
}
