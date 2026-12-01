/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Functions for genome quality values kept in meta
    (completeness, contamination, stats_generation_software)

    parseStatsTable, isNotAssigned and mergeSoftware are copied from
    nf-core/seqsubmit (subworkflows/local/utils_nfcore_seqsubmit_pipeline), used by
    PROKARYOTIC_GENOME_EVALUATION and EUKARYOTIC_GENOME_EVALUATION. Keep them in sync.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// Read completeness and contamination (2nd and 3rd column) from the first data row of a
// single-genome stats table (CheckM2 quality report, EukCC eukcc.tsv)
//
def parseStatsTable(meta, table, software) {
    def lines  = table.readLines()
    def values = lines.size() > 1 ? lines[1].split('\t') : null
    return [
        meta,
        values ? values[1] : null,
        values ? values[2] : null,
        software
    ]
}

//
// True if a completeness/contamination value is missing (EukCC reports NA, empty for no result)
//
def isNotAssigned(value) {
    return value == null || value.toString().trim().toUpperCase() in ['', 'NA', 'NAN']
}

//
// Append tools to an existing ';'-separated stats_generation_software value, without duplicates
//
def mergeSoftware(existing, tools) {
    def existing_tools = existing ? existing.toString().tokenize(';').collect { tool -> tool.trim() } : []
    def merged = (existing_tools + tools.findAll { tool -> tool }.collect { tool -> tool.toString() }).unique()
    return merged ? merged.join(';') : null
}

/*
    eukrecover-specific
*/

//
// Genome id from a fasta file name: ERZ123_bin1.fa(.gz) -> ERZ123_bin1
//
def genomeId(fasta) {
    return fasta.name.replaceFirst(/\.(fa|fasta|fna)(\.gz)?$/, '')
}

//
// MIMAG medium quality (qs50): completeness >= 50 and contamination <= 5
//
def isMediumQuality(meta) {
    def completeness  = meta.completeness?.toString()
    def contamination = meta.contamination?.toString()
    if ( !completeness?.isNumber() || !contamination?.isNumber() ) {
        return false
    }
    def comp = completeness.toDouble()
    def cont = contamination.toDouble()
    return comp >= 50 && comp <= 100 && cont >= 0 && cont <= 5
}

//
// One CSV line per genome: <genome file name>,completeness,contamination[,stats_generation_software]
// Used for dRep --genomeInfo (without software) and for the ENA upload table (with software).
//
def qualityCsvLine(meta, fasta, with_software) {
    def name   = fasta.name.replaceFirst(/\.gz$/, '')
    def values = [ name, meta.completeness, meta.contamination ]
    if ( with_software ) {
        values << meta.stats_generation_software
    }
    return values.join(',')
}

/*
    Taxonomy, RNA and the per-genome metadata table
*/

//
// Rows of a CSV file with a header as maps: [ [ column: value ] ]
//
def readCsvRows(csv) {
    def lines = csv.readLines().findAll { line -> line.trim() }
    if ( !lines ) {
        return []
    }
    def header = lines[0].split(',', -1)*.trim()
    return lines.drop(1).collect { line -> [ header, line.split(',', -1)*.trim() ].transpose().collectEntries() }
}

//
// dRep clusters from data_tables Cdb.csv (genome, secondary_cluster) and Wdb.csv (genome, cluster):
// [ genome file name: file name of its cluster representative ]
//
def parseDrepClusters(tables) {
    def cdb = tables.find { table -> table.name == 'Cdb.csv' }
    def wdb = tables.find { table -> table.name == 'Wdb.csv' }
    if ( !cdb || !wdb ) {
        error("dRep Cdb.csv or Wdb.csv not found in ${tables*.name}")
    }
    def representative_of_cluster = readCsvRows(wdb).collectEntries { row -> [ (row.cluster): row.genome ] }
    return readCsvRows(cdb).collectEntries { row -> [ (row.genome): representative_of_cluster[row.secondary_cluster] ] }
}

//
// COUNT_RNA decision (<name>\tTrue|False) as a boolean, null if the file is empty (-stub)
//
def parseRnaDecision(tsv) {
    def lines = tsv.readLines().findAll { line -> line.trim() }
    return lines ? lines[0].split('\t')[1].trim().equalsIgnoreCase('true') : null
}

//
// Domain from an NCBI lineage (names or taxids): euk, arc or bac (default)
//
def domainFromLineage(lineage) {
    def lineage_lower = lineage ? lineage.toString().toLowerCase() : ''
    def parts = lineage_lower.tokenize(';').collect { part -> part.trim() }
    if ( lineage_lower.contains('eukaryot') || '2759' in parts ) {
        return 'euk'
    }
    if ( lineage_lower.contains('archaea') || '2157' in parts ) {
        return 'arc'
    }
    return 'bac'
}

//
// Per-genome metadata table (TSV) written from meta, published in <outdir>/<domain>/stats/.
// Empty NCBI_lineage: not classified. Empty RNA_presence: RNA not predicted (not a dRep representative).
//
def genomeMetadataHeader() {
    return [ 'genome', 'completeness', 'contamination', 'stats_generation_software', 'genome_coverage', 'NCBI_lineage', 'RNA_presence', 'domain' ].join('\t')
}

def genomeMetadataLine(meta, fasta) {
    return [
        fasta.name.replaceFirst(/\.gz$/, ''),
        meta.completeness,
        meta.contamination,
        meta.stats_generation_software,
        meta.genome_coverage ?: '',
        meta.NCBI_lineage ?: '',
        meta.RNA_presence == null ? '' : (meta.RNA_presence ? 'True' : 'False'),
        meta.domain ?: ''
    ].join('\t')
}

//
// COVERAGE_RECYCLER <genome>_coverage.txt files (<genome file name>\t<coverage>):
// [ genome file name: coverage ]. Coverage is the contig-length-weighted mean depth of the genome.
//
def parseCoverageFiles(files) {
    return [ files ].flatten().collectEntries { coverage_file ->
        def cols = coverage_file.text.trim().split('\t')
        [ (cols[0]): cols[1] ]
    }
}

//
// meta of a genome after taxonomy and RNA of the MAGs (dRep representatives):
// a MAG gets its own values, other cluster members get NCBI_lineage and domain of their MAG.
// mags: [ MAG file name: MAG meta ]. Genomes dRep left out of clustering get no lineage.
//
def withMagTaxonomy(meta, fasta, mags) {
    def mag = mags[meta.drep_representative]
    if ( mag && fasta.name == meta.drep_representative ) {
        return mag
    }
    return meta + [
        NCBI_lineage: mag?.NCBI_lineage,
        domain      : meta.domain ?: mag?.domain ?: domainFromLineage(mag?.NCBI_lineage)
    ]
}
