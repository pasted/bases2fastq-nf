process DISS_RESCUE_SPATIAL_VALIDATION {

    tag "${meta.id}"

    publishDir "${params.diss_outdir}/stage05l_rescue_validation",
        mode: 'copy'

    input:
    tuple val(meta),
          path(mismatch),
          path(frozen),
          path(exact_matches)

    val(analysis_root)
    path(validation_script)

    output:
    tuple val(meta),
          path("rescue_reads_spatially_annotated.parquet"),
          emit: annotated

    path "rescue_validation_summary.tsv",
        emit: summary

    script:
    """
    python -u ${validation_script} \\
        --analysis-root "${analysis_root}" \\
        --rescue "${mismatch}" \\
        --frozen-evidence "${frozen}" \\
        --exact-matches "${exact_matches}" \\
        --outdir . \\
        --batch-size 100000
    """
}
