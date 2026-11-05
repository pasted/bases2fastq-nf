process DISS_GUIDE_MISMATCH_RESCUE {

    tag "${meta.well}"

    input:
    tuple val(meta), path(fastq)
    path(scanner_script)

    output:
    tuple val(meta),
          path("well_${meta.well}"),
          emit: per_well

    script:
    """
    python -u ${scanner_script} \\
        --fastq "${fastq}" \\
        --well "${meta.well}" \\
        --max-mismatches 2 \\
        --outdir "well_${meta.well}"
    """
}
