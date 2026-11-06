process DISS_GUIDE_MISMATCH_RESCUE {

    tag "${meta.well}"

    input:
    tuple val(meta), path(fastq)
    path(scanner_script)
    path(manifest_loader)
    path(guide_manifest)

    output:
    tuple val(meta),
          path("well_${meta.well}"),
          emit: per_well

    script:
    """
    python -u ${scanner_script} \\
        --fastq "${fastq}" \\
        --well "${meta.well}" \\
        --guide-manifest "${guide_manifest}" \\
        --max-mismatches 2 \\
        --outdir "well_${meta.well}"
    """
}
