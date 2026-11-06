process DISS_CROSS_GUIDE_SPECIFICITY {

    tag "${meta.id}"

    publishDir "${params.diss_outdir}/stage05l_cross_guide_specificity",
        mode: 'copy'

    input:
    tuple val(meta),
          path(mismatch),
          path(spatial),
          path(frozen),
          val(fastq_wells),
          path(fastqs, stageAs: 'fastqs/read????.fastq.gz'),
          path(spec_script),
          path(manifest_loader),
          path(guide_manifest)

    output:
    tuple val(meta),
          path("rescue_all_guide_distances.parquet"),
          emit: distances

    path "*.tsv",
        emit: reports

    path "rescue_pair_completion_by_specificity_policy_detail.parquet",
        emit: pair_detail

    script:
    def staged_fastqs = fastqs instanceof List ? fastqs : [fastqs]

    if (fastq_wells.size() != staged_fastqs.size()) {
        error "FASTQ well/path count mismatch"
    }

    def fastq_map_commands = (0..<fastq_wells.size()).collect { i ->
        "printf '%s\\t%s\\n' '${fastq_wells[i]}' '${staged_fastqs[i]}' >> fastq_inputs/fastq_map.tsv"
    }.join('\n')

    """
    mkdir -p fastq_inputs
    printf '%s\\t%s\\n' well fastq > fastq_inputs/fastq_map.tsv
    ${fastq_map_commands}

    mkdir -p \\
        stage05l_guide_mismatch_rescue \\
        stage05l_rescue_validation \\
        stage05k_final_guide_calls

    ln -s "\$PWD/${mismatch}" \\
        stage05l_guide_mismatch_rescue/guide_matches_hamming_0_2.parquet

    ln -s "\$PWD/${spatial}" \\
        stage05l_rescue_validation/rescue_reads_spatially_annotated.parquet

    ln -s "\$PWD/${frozen}" \\
        stage05k_final_guide_calls/cell_guide_evidence.tsv

    python -u ${spec_script} \\
        --analysis-root . \\
        --fastq-map fastq_inputs/fastq_map.tsv \\
        --outdir . \\
        --guide-manifest "${guide_manifest}" \\
        --progress-every 1000000
    """
}
