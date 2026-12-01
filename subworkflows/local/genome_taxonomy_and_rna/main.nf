//
// Taxonomy and RNA of dRep cluster representatives, kept in meta.
// The lineage of each representative is propagated to all members of its cluster.
//

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT FUNCTIONS / MODULES / SUBWORKFLOWS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { TAXONOMY_ASSIGNMENT } from '../taxonomy_assignment/main'
include { RNA_DETECTION       } from '../rna_detection/main'

include { domainFromLineage; parseDrepClusters; parseRnaDecision } from '../utils_genome_evaluation'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SUBWORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow GENOME_TAXONOMY_AND_RNA {

    take:
    ch_genomes             // channel: [ val(meta), path(fasta) ] - all genomes given to dRep
    ch_representatives     // channel: [ val(meta), [ path(fasta) ] ] - dRep dereplicated_genomes
    ch_drep_tables         // channel: [ val(meta), [ path(csv) ] ] - dRep data_tables (Cdb.csv and Wdb.csv are used)
    taxonomy_tool          // val: catpack or gtdbtk
    cat_db                 // val: CAT_pack database directory (db/ and tax/) or .tar.gz, used with catpack
    gtdbtk_db              // val: GTDB-Tk database directory or .tar.gz, used with gtdbtk
    gtdbtk_ar53_metadata   // val: GTDB ar53_metadata_r*.tsv(.gz), used with gtdbtk
    gtdbtk_bac120_metadata // val: GTDB bac120_metadata_r*.tsv(.gz), used with gtdbtk
    trna_limit             // val: minimum number of distinct tRNAs for RNA_presence
    rrna_limit             // val: minimum percentage of rRNA gene length for a gene to count as present

    main:

    // [ genome file name: representative file name ]
    ch_clusters = ch_drep_tables
        .map { _meta, tables -> parseDrepClusters([ tables ].flatten()) }

    ch_genomes_by_name = ch_genomes
        .map { meta, fasta -> [ fasta.name, meta, fasta ] }

    ch_representative_names = ch_representatives
        .flatMap { _meta, fastas -> [ fastas ].flatten().collect { fasta -> [ fasta.name, true ] } }

    // representatives with their meta (dRep keeps file names)
    ch_genomes_representatives = ch_genomes_by_name
        .join( ch_representative_names )
        .map { _name, meta, fasta, _is_representative -> [ meta, fasta ] }

    /* -- Taxonomy of representatives -- */
    TAXONOMY_ASSIGNMENT(
        ch_genomes_representatives,
        taxonomy_tool,
        cat_db,
        gtdbtk_db,
        gtdbtk_ar53_metadata,
        gtdbtk_bac120_metadata
    )

    // [ representative file name: lineage ], lineage is null if not classified
    ch_representative_lineages = TAXONOMY_ASSIGNMENT.out.lineage
        .join( ch_genomes_representatives, failOnMismatch: true )
        .map { _meta, lineage, fasta -> [ fasta.name, lineage ] }
        .toList()
        .map { pairs -> pairs.collectEntries() }

    // every genome gets the lineage of its cluster representative
    ch_genomes_taxonomy = ch_genomes
        .combine( ch_clusters )
        .combine( ch_representative_lineages )
        .map { meta, fasta, clusters, lineages ->
            def lineage = lineages[ clusters[fasta.name] ?: fasta.name ]
            [ meta + [ NCBI_lineage: lineage, domain: meta.domain ?: domainFromLineage(lineage) ], fasta ]
        }

    /* -- tRNA and rRNA of representatives -- */
    ch_rna_input = ch_genomes_taxonomy
        .map { meta, fasta -> [ fasta.name, meta, fasta ] }
        .join( ch_representative_names, remainder: true )
        .branch { _name, _meta, _fasta, is_representative ->
            representative: is_representative
            other:          true
        }

    ch_rna_representatives = ch_rna_input.representative
        .map { _name, meta, fasta, _is_representative -> [ meta, fasta ] }

    RNA_DETECTION(
        ch_rna_representatives,
        trna_limit,
        rrna_limit
    )

    ch_representatives_annotated = ch_rna_representatives
        .join( RNA_DETECTION.out.rna_detected, failOnMismatch: true )
        .map { meta, fasta, rna_decision -> [ meta + [ RNA_presence: parseRnaDecision(rna_decision) ], fasta ] }

    ch_genomes_annotated = ch_representatives_annotated
        .mix( ch_rna_input.other.map { _name, meta, fasta, _is_representative -> [ meta, fasta ] } )

    emit:
    genomes         = ch_genomes_annotated          // channel: [ val(meta), path(fasta) ] - all genomes, meta + NCBI_lineage, domain (RNA_presence for representatives)
    representatives = ch_representatives_annotated  // channel: [ val(meta), path(fasta) ] - representatives (MAGs), meta + NCBI_lineage, domain, RNA_presence
}
