process DISS_GUIDE_FAMILY_CLASSIFICATION {

    tag "${meta.id}"

    input:
    tuple val(meta), path(cells), path(assignments)
    path classifier_script
    path guide_manifest
    path manifest_loader

    output:
    tuple val(meta),
        path("guide_family/diss_cells_guide_family_classes.parquet"),
        path("guide_family/guide_family_classification_manifest.json"),
        emit: classified

    script:
    """
    python ${classifier_script} \\
        --cells ${cells} \\
        --assignments ${assignments} \\
        --guide-manifest "${guide_manifest}" \\
        --outdir guide_family
    """
}
