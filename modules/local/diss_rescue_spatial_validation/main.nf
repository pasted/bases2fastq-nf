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
    path(spatial_points)
    val(expected_wells_csv)
    val(primer_tube)
    val(pilot_regression)
    path(validation_script)
    path(manifest_loader)
    path(guide_manifest)

    output:
    tuple val(meta),
          path("rescue_reads_spatially_annotated.parquet"),
          emit: annotated

    path "rescue_validation_summary.tsv",
        emit: summary

    script:
    def pilot_arg = pilot_regression ? '--pilot-regression' : ''

    """
    python -u ${validation_script} \\
        --analysis-root "${analysis_root}" \\
        --rescue "${mismatch}" \\
        --frozen-evidence "${frozen}" \\
        --exact-matches "${exact_matches}" \\
        --outdir . \\
        --spatial-points-root "${spatial_points}" \\
        --primer-tube "${primer_tube}" \\
        --expected-wells "${expected_wells_csv}" \\
        --guide-manifest "${guide_manifest}" \\
        --batch-size 100000 ${pilot_arg}
    """
}
