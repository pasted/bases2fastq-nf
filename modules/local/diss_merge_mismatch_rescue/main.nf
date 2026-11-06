process DISS_MERGE_MISMATCH_RESCUE {

    tag "DISS"

    publishDir "${params.diss_outdir}/stage05l_guide_mismatch_rescue",
        mode: 'copy'

    input:
    path(well_dirs)
    path(merge_script)
    val(pilot_regression)
    val(expected_wells)

    output:
    path "guide_matches_hamming_0_2.parquet",
        emit: merged

    path "rescue_by_well.tsv",
        emit: well_summary

    path "ambiguous_guide_matches.tsv.gz",
        emit: ambiguous

    script:
    def regression_arg = pilot_regression ? '--pilot-regression' : ''

    """
    python -u ${merge_script} \\
        --input-dir . \\
        --outdir . \\
        --expected-wells ${expected_wells} \\
        ${regression_arg}
    """
}
