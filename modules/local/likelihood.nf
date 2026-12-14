process LIKELIHOOD {

    label 'vi_stats'

    input:
    tuple val(sample_id), path(alignments)
    path allele_weights

    output:
    tuple val(sample_id), path("${sample_id}_read_scores.npz"), emit: scores
    tuple val(sample_id), path("${sample_id}_read_counts.json"), emit: counts
    path "versions.yml", emit: versions

    script:
    def weights_opt = allele_weights ? "--allele-weights \"${allele_weights}\"" : ''
    """
    read_likelihood.py \\
        --alignments "${alignments}" \\
        --scores "${sample_id}_read_scores.npz" \\
        --counts "${sample_id}_read_counts.json" \\
        ${weights_opt} \\
        ${params.read_assignments ? '--read-names' : ''}
    python_versions.py "${task.process}" > versions.yml
    """

    stub:
    """
    touch ${sample_id}_read_scores.npz
    echo '{"assigned_count": 0, "unassigned_count": 0}' > ${sample_id}_read_counts.json
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: stub
    END_VERSIONS
    """
}
