process IDENTICAL_16S {

    label 'vi_database'

    // Built once per database FASTA/weights, taxonomy and identical_16s.py when the database
    // directory has no identical_16s.tsv; kept beside the cached indexes so a later run reuses it.
    storeDir "${params.index_cache_dir ?: "${params.output_dir}/index_cache"}"

    input:
    path species_fasta
    path taxonomy_tsv
    path allele_weights
    val table_name

    output:
    path "${table_name}.tsv", emit: table
    path "${table_name}.cross_genus.tsv", emit: cross_genus
    path "${table_name}.versions.yml", emit: versions

    script:
    def weights_opt = allele_weights ? "--allele-weights \"${allele_weights}\"" : ''
    """
    identical_16s.py \\
        --fasta "${species_fasta}" \\
        ${weights_opt} \\
        --taxonomy "${taxonomy_tsv}" \\
        --output "${table_name}.tsv" \\
        --cross-genus "${table_name}.cross_genus.tsv"
    python_versions.py "${task.process}" > ${table_name}.versions.yml
    """

    stub:
    """
    printf 'tax_id\\tspecies\\tgenus\\tgroup\\tgroup_size\\tidentical_16s_species\\n' > ${table_name}.tsv
    printf 'md5\\tspecies_count\\tsequence_ids\\ttax_ids\\tspecies\\tgenera\\tfamilies\\tphyla\\n' > ${table_name}.cross_genus.tsv
    cat <<-END_VERSIONS > ${table_name}.versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
