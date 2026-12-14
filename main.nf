// main.nf – NanoVI: Taxonomic classification via variational inference
nextflow.enable.dsl = 2

include { validateParameters; samplesheetToList } from 'plugin/nf-schema'

// ─── PARAMETER TYPES ────────────────────────────────────────────────────────
// Defaults are in nextflow.config and descriptions in nextflow_schema.json. The
// types make Nextflow convert values given on the command line, which arrive as
// strings (on Nextflow 26.04, `--keep_counts false` was the truthy string "false"),
// and reject values of the wrong type (F40)
params {
    // General
    cmd: String
    output_dir: String

    // Abundance
    input: String?
    db: String?
    db_index: String?
    index_cache_dir: String?
    taxonomy_tsv: String?
    kmer_size: Integer
    N: Integer
    K: String
    type: String
    split_prefix: String
    min_length: Integer
    max_length: Integer
    min_quality: Integer?
    keep_counts: Boolean
    keep_files: Boolean
    binomial_names: Boolean

    // Abundance estimation (RUN_VI)
    estimator: String
    min_abundance: Float
    vi_tolerance: Float
    vi_max_iterations: Integer
    alpha_prior: Float
    vi_elbo_threshold: Float
    credible_intervals: Boolean
    read_assignments: Boolean
    ambiguity_groups: Boolean
    cell_abundance: Boolean

    // Run report (F60, D42)
    report: Boolean
    report_metadata: String?

    // Build database
    db_name: String
    gtdb_ssu: String?
    gtdb_metadata: String?
    merge_gtdb_suffixes: Boolean
    gtdb_min_length: Integer
    gtdb_max_length: Integer
    draft_weight: Float
    export_species_fasta: Boolean
    sequences: String?
    seq2tax: String?
    ncbi_taxonomy: String?
    taxonomy_list: String?
    cross_genus_rule: String
    copy_numbers: String?
    rrndb_pantaxa: String?

    // Post-processing
    input_tsv: String?
    input_dir: String?
    rank: String?

    // Resource caps (F28)
    max_cpus: Integer
    max_memory: MemoryUnit
    max_time: Duration
}

// ─── SUBWORKFLOW INCLUDES ───────────────────────────────────────────────────
include { ABUNDANCE }          from './subworkflows/local/abundance'
include { BUILD_DATABASE }     from './subworkflows/local/build_database'
include { BUILD_GTDB_DATABASE } from './subworkflows/local/build_database'
include { COLLAPSE_TAXONOMY }  from './subworkflows/local/postprocessing'
include { COMBINE_OUTPUTS }    from './subworkflows/local/postprocessing'
include { REPORT }             from './modules/local/report'

// ─── MAIN WORKFLOW ──────────────────────────────────────────────────────────
workflow {

    // ─── PARAMETER VALIDATION ───────────────────────────────────────────────
    // Types, ranges, enums and paths from nextflow_schema.json (F40)
    validateParameters()

    // ─── VERSION LOGGING ────────────────────────────────────────────────────
    log.info """
    ================================================
      NanoVI Pipeline v${workflow.manifest.version}
    ================================================
      Command    : ${params.cmd}
      Input      : ${params.input}
      Database   : ${params.db}${params.db_index ? "\n      Index      : ${params.db_index}" : ''}
      Output     : ${params.output_dir}
      K-mer size : ${params.kmer_size}
    ================================================
    """.stripIndent()

    // ─── SUBCOMMAND: ABUNDANCE ──────────────────────────────────────────────
    if (params.cmd == 'abundance') {

        // Validate inputs
        if (!params.input)
            error "Please provide --input (samplesheet CSV or FASTQ directory)"
        if (!params.db)
            error "Please provide --db (path to reference database)"

        def db_dir = file(params.db)
        if (!db_dir.exists())
            error "Database directory not found: ${params.db}"

        // Prefer alleles.fasta + allele_species_weights.tsv when present; fall back to legacy species_taxid.fasta
        def db_index = params.db_index ? file(params.db_index) : null
        def alleles_fasta = file("${params.db}/alleles.fasta")
        def weights_candidate = file("${params.db}/allele_species_weights.tsv")
        def legacy_fasta = file("${params.db}/species_taxid.fasta")
        if (alleles_fasta.exists() && !weights_candidate.exists() && !legacy_fasta.exists())
            error "Database ${params.db} contains alleles.fasta without allele_species_weights.tsv"
        def use_allele_graph = alleles_fasta.exists() && weights_candidate.exists()
        def fasta_file = use_allele_graph ? alleles_fasta : legacy_fasta
        def allele_weights = use_allele_graph || (db_index && weights_candidate.exists()) ? weights_candidate : null
        if (!db_index && !fasta_file.exists())
            error "Reference FASTA not found: ${params.db}/alleles.fasta (or ${params.db}/species_taxid.fasta)"

        def taxonomy_tsv = params.taxonomy_tsv ?: "${params.db}/taxonomy.tsv"
        def tax_file = file(taxonomy_tsv)
        if (!tax_file.exists())
            error "Taxonomy file not found: ${taxonomy_tsv}"

        if (params.min_length >= params.max_length)
            error "min_length (${params.min_length}) must be less than max_length (${params.max_length})"

        if (params.credible_intervals && params.estimator != 'vb')
            error "--credible_intervals needs --estimator vb: the EM estimator gives no posterior"

        // Input: samplesheet or directory
        if (params.input.endsWith('.csv')) {
            // Samplesheet mode
            log.info "Reading samplesheet: ${params.input}"
            // Rows checked against assets/schema_input.json: name pattern, unique
            // IDs, FASTQ extension, and the file exists (local, relative or remote)
            def rows = samplesheetToList(params.input, "${projectDir}/assets/schema_input.json")
            if (!rows)
                error "Samplesheet has no data rows: ${params.input}"
            input_reads = channel.fromList(rows)
                .map { meta, fastq -> tuple(meta.id, fastq) }
        } else {
            // Directory mode (backward compatible): the sample ID is the file name
            // without its FASTQ extension, so S1.run1.fastq.gz gives S1.run1
            log.info "Discovering FASTQs from directory: ${params.input}"
            def fastq_ext = /\.(fastq|fq)(\.gz)?$/
            def fastqs = files("${params.input}/**").findAll { f -> f.name =~ fastq_ext }
            if (!fastqs)
                error "No FASTQ files found in ${params.input}"
            def by_sample = fastqs.groupBy { f -> f.name.replaceAll(fastq_ext, '') }
            def clashes = by_sample.findAll { id, fs -> fs.size() > 1 }
            if (clashes) {
                def listing = clashes.collect { id, fs ->
                    "  ${id}: ${fs.collect { it.toString() }.sort().join(', ')}"
                }.sort().join('\n')
                error "Several FASTQ files in ${params.input} give the same sample ID; rename them or use a samplesheet:\n${listing}"
            }
            // The same rule as assets/schema_input.json for samplesheets (F53, D35). The first
            // character is a letter or digit: an ID starting with '-' makes the file names
            // passed to the bin/ scripts read as options
            def bad_ids = by_sample.keySet().findAll { id -> !(id ==~ /[A-Za-z0-9][A-Za-z0-9._-]*/) }.sort()
            if (bad_ids)
                error "Sample IDs from FASTQ file names must start with a letter or digit and may only use letters, digits, '.', '_' and '-'; rename these files or use a samplesheet:\n" +
                    bad_ids.collect { id -> "  ${by_sample[id][0]}" }.join('\n')
            input_reads = channel.fromList(
                by_sample.collect { id, fs -> tuple(id, fs[0]) }.sort { it[0] }
            )
        }

        // The database's identical-16S tables match its own taxonomy.tsv; with another
        // --taxonomy_tsv they are rebuilt from the FASTA / allele_species_weights.tsv
        def same_db_tax = tax_file == file("${params.db}/taxonomy.tsv")
        def identical_file = file("${params.db}/identical_16s.tsv")
        def identical_16s = identical_file.exists() && same_db_tax ? identical_file : null
        def cross_genus_file = file("${params.db}/cross_genus_identical.tsv")
        def cross_genus_16s = cross_genus_file.exists() && same_db_tax ? cross_genus_file : null

        // The database's 16S copy numbers (F58, D40), only with --cell_abundance
        def copy_numbers = null
        if (params.cell_abundance) {
            copy_numbers = file("${params.db}/copy_numbers.tsv")
            if (!copy_numbers.exists())
                error "--cell_abundance needs copy_numbers.tsv in the database directory (${params.db}). " +
                    "Build the database with copy numbers: bin/build_gtdb_db.py --gtdb-metadata (GTDB), or " +
                    "--cmd build-database --copy_numbers <table> or --rrndb_pantaxa <file>"
            // Its tax IDs are those of the database's own taxonomy.tsv: the same path, or the same
            // bytes (a link or a copy). Not toRealPath(), which a remote file system (S3) may not
            // support (F74 c)
            def db_tax = file("${params.db}/taxonomy.tsv")
            def same_tax = tax_file == db_tax || (db_tax.exists() && tax_file.bytes == db_tax.bytes)
            if (!same_tax)
                error "--cell_abundance uses ${params.db}/copy_numbers.tsv, which matches the database's own taxonomy.tsv; " +
                    "it cannot be used with another --taxonomy_tsv (${taxonomy_tsv})"
        }
        // The copy-number sources are build-database options (F58)
        ['copy_numbers', 'rrndb_pantaxa'].findAll { params[it] }.each {
            log.warn "--${it} is a build-database option and is ignored by --cmd abundance; " +
                "--cell_abundance reads copy_numbers.tsv from --db"
        }
        ['gtdb_ssu', 'gtdb_metadata'].findAll { params[it] }.each {
            log.warn "--${it} is a build-database option and is ignored by --cmd abundance"
        }
        // These have defaults, so only a changed value is warned about
        changedFromDefault(['merge_gtdb_suffixes', 'gtdb_min_length', 'gtdb_max_length', 'draft_weight', 'export_species_fasta', 'cross_genus_rule']).each {
            log.warn "--${it} is a build-database option and is ignored by --cmd abundance"
        }

        ABUNDANCE(input_reads, fasta_file, tax_file, db_index, identical_16s, cross_genus_16s, copy_numbers, allele_weights)
        versions = ABUNDANCE.out.versions

        // The run report (F60, D42) reads what the run publishes, collected here and
        // rendered after software_versions.yml is written
        if (params.report) {
            def byName = { a, b -> a.name <=> b.name }
            report_tables = ABUNDANCE.out.results
                .mix(ABUNDANCE.out.groups, ABUNDANCE.out.cell, ABUNDANCE.out.read_assignments)
                .toSortedList(byName)
            report_consolidated = ABUNDANCE.out.otu_abundance
                .mix(ABUNDANCE.out.tax_table, ABUNDANCE.out.sample_metadata)
                .toSortedList(byName)
            report_qc = ABUNDANCE.out.qc_json.flatten().toSortedList(byName)
        }
        else if (params.report_metadata) {
            log.warn "--report_metadata is used only with --report"
        }
    }

    // ─── SUBCOMMAND: BUILD-DATABASE ─────────────────────────────────────────
    else if (params.cmd == 'build-database' && params.gtdb_ssu) {
        // From a GTDB SSU file (F62, D44): the lineages are in its FASTA headers
        def other = ['sequences', 'seq2tax', 'taxonomy_list', 'ncbi_taxonomy', 'rrndb_pantaxa'].findAll { params[it] }
        if (other)
            error "--gtdb_ssu builds the database from a GTDB SSU file; leave out " + other.collect { "--${it}" }.join(', ')
        if (params.gtdb_metadata && params.copy_numbers)
            error "For build-database provide at most one of --gtdb_metadata or --copy_numbers"
        if (params.gtdb_min_length > params.gtdb_max_length)
            error "gtdb_min_length (${params.gtdb_min_length}) must be at most gtdb_max_length (${params.gtdb_max_length})"
        // --gtdb_metadata: comma-separated files or globs; a comma inside {} belongs to the glob
        def metadata = []
        params.gtdb_metadata?.split(/,(?![^{]*\})/)*.trim()?.findAll()?.each { entry ->
            def found = files(entry)
            if (!found)
                error "--gtdb_metadata: ${entry} matches no file"
            found.findAll { !it.exists() }.each { error "--gtdb_metadata: file not found: ${it}" }
            metadata.addAll(found)
        }
        // A file named twice (by a glob and by its name) is read once
        metadata = metadata.unique { it.toAbsolutePath().normalize() }
        // Two files of one name would be staged on top of each other (F74 b)
        metadata.groupBy { it.name }.findAll { name, same -> same.size() > 1 }.each { name, same ->
            error "--gtdb_metadata: ${same.size()} files are named ${name} (${same.join(', ')}); give each a distinct name"
        }

        BUILD_GTDB_DATABASE(
            channel.value(file(params.gtdb_ssu)),
            channel.value(metadata),
            params.copy_numbers ? channel.value(file(params.copy_numbers)) : channel.value([])
        )
        versions = BUILD_GTDB_DATABASE.out.versions
    }

    else if (params.cmd == 'build-database') {
        // BUILD_DB does not read --merge_gtdb_suffixes or --gtdb_min_length, so a changed value is refused too
        def gtdb_only = ['gtdb_metadata'].findAll { params[it] } +
            changedFromDefault(['merge_gtdb_suffixes', 'gtdb_min_length', 'gtdb_max_length', 'draft_weight', 'export_species_fasta'])
        if (gtdb_only)
            error gtdb_only.collect { "--${it}" }.join(' and ') + " needs --gtdb_ssu (a GTDB SSU file)"
        if (!params.sequences || !params.seq2tax)
            error "For build-database you must provide --sequences and --seq2tax, or --gtdb_ssu (a GTDB SSU file)"
        if (!params.taxonomy_list == !params.ncbi_taxonomy)
            error "For build-database provide exactly one of --taxonomy_list or --ncbi_taxonomy"
        if (params.copy_numbers && params.rrndb_pantaxa)
            error "For build-database provide at most one of --copy_numbers or --rrndb_pantaxa"
        if (params.rrndb_pantaxa && !params.ncbi_taxonomy)
            error "--rrndb_pantaxa needs --ncbi_taxonomy: rrnDB is looked up by NCBI taxid"

        // main.py takes the taxonomy source as --taxonomy-list <file> or --ncbi-taxonomy <dir>
        def taxonomy_flag = params.taxonomy_list ? '--taxonomy-list' : '--ncbi-taxonomy'
        def taxonomy_path = params.taxonomy_list ?: params.ncbi_taxonomy
        // 16S copy numbers (F58): a table or rrnDB's pan-taxa statistics, or none
        def copy_flag = params.copy_numbers ? '--copy-numbers' : (params.rrndb_pantaxa ? '--rrndb-pantaxa' : '')
        def copy_source = params.copy_numbers ?: params.rrndb_pantaxa

        BUILD_DATABASE(
            channel.value(file(params.sequences)),
            channel.value(file(params.seq2tax)),
            channel.value(file(taxonomy_path)),
            taxonomy_flag,
            copy_source ? channel.value(file(copy_source)) : channel.value([]),
            copy_flag
        )
        versions = BUILD_DATABASE.out.versions
    }

    // ─── SUBCOMMAND: COLLAPSE-TAXONOMY ──────────────────────────────────────
    else if (params.cmd == 'collapse-taxonomy') {
        if (!params.input_tsv)
            error "For collapse-taxonomy you must provide --input_tsv"
        validateRank('collapse-taxonomy')

        COLLAPSE_TAXONOMY(
            channel.value(file(params.input_tsv)),
            channel.value(params.rank)
        )
        versions = COLLAPSE_TAXONOMY.out.versions
    }

    // ─── SUBCOMMAND: COMBINE-OUTPUTS ────────────────────────────────────────
    else if (params.cmd == 'combine-outputs') {
        if (!params.input_dir)
            error "For combine-outputs you must provide --input_dir"
        validateRank('combine-outputs')
        // Only the per-sample tables are combined; without any the combined table was empty (F49)
        if (!files("${params.input_dir}/*_rel-abundance.tsv"))
            error "No per-sample tables (*_rel-abundance.tsv) in ${params.input_dir}"

        COMBINE_OUTPUTS(
            channel.value(file(params.input_dir)),
            channel.value(params.rank)
        )
        versions = COMBINE_OUTPUTS.out.versions
    }

    // ─── UNKNOWN COMMAND ────────────────────────────────────────────────────
    else {
        error "Unrecognized command: ${params.cmd}. Use: abundance, build-database, collapse-taxonomy, or combine-outputs"
    }

    // ─── SOFTWARE VERSIONS ──────────────────────────────────────────────────
    software_versions = softwareVersionsToYAML(versions)
        .collectFile(storeDir: "${params.output_dir}/pipeline_info", name: 'software_versions.yml', sort: true, newLine: true)

    // ─── RUN REPORT ─────────────────────────────────────────────────────────
    // After software_versions.yml, which the report reads; its own versions go in
    // report/versions.yml and its methods, not in that file (D42)
    if (params.cmd != 'abundance' && (params.report || params.report_metadata)) {
        log.warn "--report and --report_metadata apply to --cmd abundance only; --cmd ${params.cmd} writes no report"
    }
    if (params.cmd == 'abundance' && params.report) {
        // assets/report goes in with a hash of its files' contents, so an edited template
        // reruns the report on -resume (a directory is cached by its path, size and mtime)
        def report_assets = file("${projectDir}/assets/report", checkIfExists: true)
        def report_assets_hash = files("${report_assets}/**", type: 'file')
            .collect { f -> "${report_assets.relativize(f)} ${f.bytes.md5()}" }
            .sort()
            .join('\n')
            .md5()
        REPORT(
            report_tables,
            report_consolidated,
            report_qc,
            software_versions,
            params.report_metadata ? file(params.report_metadata, checkIfExists: true) : [],
            [report_assets, report_assets_hash],
            reportParamsJson(),
            workflow.start.withOffsetSameInstant(java.time.ZoneOffset.UTC).toLocalDate().toString()
        )
    }
}

// ─── HELPERS ────────────────────────────────────────────────────────────────

// Software versions (nf-core style): each process writes a versions.yml keyed by its
// full name; keep the process name only, drop the copies that per-sample tasks write,
// and add the pipeline and Nextflow versions
def processVersionsFromYAML(yaml_file) {
    def yaml = new org.yaml.snakeyaml.Yaml()
    def versions = yaml.load(yaml_file.text).collectEntries { k, v -> [k.tokenize(':')[-1], v] }
    return yaml.dumpAsMap(versions).trim()
}

def workflowVersionToYAML() {
    return """
    Workflow:
        ${workflow.manifest.name}: ${workflow.manifest.version}
        Nextflow: ${workflow.nextflow.version}
    """.stripIndent().trim()
}

// The run parameters the report's methods list (F60), as one line of JSON
def reportParamsJson() {
    def keys = ['input', 'db', 'taxonomy_tsv', 'db_index', 'type', 'kmer_size', 'N', 'K', 'min_length', 'max_length',
                'min_quality', 'estimator', 'min_abundance', 'vi_tolerance', 'vi_max_iterations', 'alpha_prior',
                'vi_elbo_threshold', 'binomial_names', 'keep_counts', 'credible_intervals', 'read_assignments',
                'ambiguity_groups', 'cell_abundance', 'report_metadata']
    def values = keys.collectEntries { k -> [k, params[k] instanceof Number || params[k] instanceof Boolean || params[k] == null ? params[k] : params[k].toString()] }
    return groovy.json.JsonOutput.toJson(values)
}

def softwareVersionsToYAML(ch_versions) {
    return ch_versions
        .map { yaml_file -> processVersionsFromYAML(yaml_file) }
        .unique()
        .mix(channel.of(workflowVersionToYAML()))
}

// The names whose value differs from its default in nextflow_schema.json (the same as
// nextflow.config's), so that a default is kept in one place
def changedFromDefault(names) {
    def props = new groovy.json.JsonSlurper().parse(file("${projectDir}/nextflow_schema.json"))['$defs']
        .values().collectEntries { it.properties ?: [:] }
    return names.findAll { params[it] != props[it].default }
}

// --rank must name a column of the per-sample tables; validateParameters() checks
// the value against the schema's enum, this checks that it is given
def validateRank(cmd) {
    def ranks = ['species', 'genus', 'family', 'order', 'class', 'phylum', 'superkingdom']
    if (!params.rank)
        error "For ${cmd} you must provide --rank (one of: ${ranks.join(', ')})"
}
