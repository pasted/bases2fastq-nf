#!/usr/bin/env nextflow

nextflow.enable.dsl = 2


/*
 * DISS analysis workflow
 *
 * Processes:
 *   1. DISS_BACKGROUND_ADJUSTED_GUIDE_CALLING
 *   2. DISS_FINAL_GUIDE_ASSIGNMENTS
 *   3. DISS_GUIDE_INTEGRATION
 *   4. DISS_GUIDE_RESCUE_AUDIT
 *   5. DISS_GUIDE_FAMILY_CLASSIFICATION
 *   6. DISS_FINAL_EXPORT
 *
 * Scientific policies:
 *   - P3_SPECIFIC is the primary guide-calling policy.
 *   - Primary guide calls require BH-adjusted q < 0.05.
 *   - FROZEN_ONLY assignments are provenance only.
 *   - Join cells using (well, cell_id).
 *   - Preserve all DISS transcripts and cells.
 *   - Do not annotate unassociated transcripts with guides.
 *   - Do not infer editing from guide assignment.
 */


// ---------------------------------------------------------------------
// Module imports
// ---------------------------------------------------------------------

include {
    DISS_GUIDE_MISMATCH_RESCUE
} from './modules/local/diss_guide_mismatch_rescue/main'

include {
    DISS_MERGE_MISMATCH_RESCUE
} from './modules/local/diss_merge_mismatch_rescue/main'

include {
    DISS_RESCUE_SPATIAL_VALIDATION
} from './modules/local/diss_rescue_spatial_validation/main'

include {
    DISS_CROSS_GUIDE_SPECIFICITY
} from './modules/local/diss_cross_guide_specificity/main'

include {
    DISS_BACKGROUND_ADJUSTED_GUIDE_CALLING
} from './modules/local/diss_background_adjusted_guide_calling/main'

include {
    DISS_FINAL_GUIDE_ASSIGNMENTS
} from './modules/local/diss_final_guide_assignments/main'

include {
    DISS_GUIDE_INTEGRATION
} from './modules/local/diss_guide_integration/main'

include {
    DISS_GUIDE_RESCUE_AUDIT
} from './modules/local/diss_guide_rescue_evidence_audit/main'

include {
    DISS_GUIDE_FAMILY_CLASSIFICATION
} from './modules/local/diss_guide_family_classification/main'

include {
    DISS_FINAL_EXPORT
} from './modules/local/diss_final_export/main'



// ---------------------------------------------------------------------
// Parameters
// ---------------------------------------------------------------------

params.diss_analysis_root = null

params.diss_rescue_parquet = null
params.diss_specificity_parquet = null

params.diss_recompute_spatial = false
params.diss_mismatch_parquet = null

params.diss_recompute_specificity = false
params.diss_recompute_mismatch = false
params.diss_fastq_root = null
params.diss_run_manifest = null
params.diss_exact_reads_parquet = null
params.diss_frozen_guide_evidence = null
params.diss_exact_matches_tsv = null
params.diss_spatial_points_root = null
params.diss_spatial_primer_tube = null
params.diss_guide_manifest = null

params.diss_pilot_regression = false

params.diss_outdir = './results/diss_nextflow'


// ---------------------------------------------------------------------
// Workflow
// ---------------------------------------------------------------------

// Normalise CLI boolean parameters before workflow execution.
// Nextflow 26.10 strict syntax requires a standalone helper function.
def boolean_flag(name, value) {
    if (value instanceof Boolean) {
        return value
    }

    if (value == null) {
        return false
    }

    def normalised = value.toString().trim().toLowerCase()

    if (!(normalised in ['true', 'false'])) {
        throw new IllegalArgumentException(
            "Invalid --${name}: expected true or false"
        )
    }

    return normalised == 'true'
}


workflow {

    def pilot_regression = boolean_flag(
        'diss_pilot_regression', params.diss_pilot_regression
    )

    def recompute_mismatch = boolean_flag(
        'diss_recompute_mismatch', params.diss_recompute_mismatch
    )

    def recompute_spatial = boolean_flag(
        'diss_recompute_spatial', params.diss_recompute_spatial
    )

    def recompute_specificity = boolean_flag(
        'diss_recompute_specificity', params.diss_recompute_specificity
    )


    // Shared DISS guide design.
    def guide_manifest_file = file(
        params.diss_guide_manifest ?: "${projectDir}/conf/diss_guides.tsv",
        checkIfExists: true
    )

    // Staged alongside the Python scripts for imports.
    def guide_manifest_loader = file(
        "${projectDir}/bin/diss_guide_manifest.py",
        checkIfExists: true
    )


    if (recompute_mismatch &&
        (!recompute_spatial ||
         !recompute_specificity)) {

        error (
            "--diss_recompute_mismatch requires both " +
            "--diss_recompute_spatial true and " +
            "--diss_recompute_specificity true"
        )
    }

    if (recompute_mismatch &&
        params.diss_mismatch_parquet) {

        error (
            "Do not supply --diss_mismatch_parquet when " +
            "--diss_recompute_mismatch is true"
        )
    }


    // -------------------------------------------------------------
    // Validate parameters
    // -------------------------------------------------------------

    if (!params.diss_analysis_root) {
        error "Required parameter: --diss_analysis_root"
    }

    if (recompute_specificity &&
        !recompute_spatial) {
        error "--diss_recompute_specificity requires --diss_recompute_spatial true"
    }

    if (recompute_specificity &&
        !params.diss_fastq_root &&
        !params.diss_run_manifest) {
        error (
            "Recomputing specificity requires either " +
            "--diss_run_manifest or --diss_fastq_root"
        )
    }

    // A manifest is the authoritative well universe for
    // general DISS runs. Directory discovery is pilot-only.
    if (!pilot_regression &&
        !params.diss_run_manifest) {

        error (
            "Non-pilot DISS runs require --diss_run_manifest " +
            "to define the expected well universe"
        )
    }

    if (recompute_spatial &&
        !pilot_regression &&
        !params.diss_spatial_primer_tube) {

        error (
            "Non-pilot spatial analysis requires " +
            "--diss_spatial_primer_tube"
        )
    }

    def spatial_primer_tube =
        params.diss_spatial_primer_tube ?: 'B02'

    def root = params.diss_analysis_root

    def meta = [
        id: 'DISS'
    ]


    // -------------------------------------------------------------
    // Input directories
    // -------------------------------------------------------------

    def exact_dir =
        "${root}/stage05k_cell_target_matrix"

    def frozen_dir =
        "${root}/stage05k_final_guide_calls"

    def rescue_dir =
        "${root}/stage05l_rescue_validation"

    def specificity_dir =
        "${root}/stage05l_cross_guide_specificity"

    def qc_dir =
        "${root}/stage05l_call_quality_assessment"

    def stability_dir =
        "${root}/stage05l_call_stability_and_calibration"

    def interoperability =
        "${root}/stage05i_interoperability_exports"


    // -------------------------------------------------------------
    // Stage05k exact annotated reads
    // -------------------------------------------------------------

    def exact_reads_path = params.diss_exact_reads_parquet

    if (!exact_reads_path && pilot_regression) {
        exact_reads_path =
            "${exact_dir}/B02_annotated_reads_with_cell_assignment.parquet"
    }

    if (!exact_reads_path) {
        error (
            "Required parameter for non-pilot runs: " +
            "--diss_exact_reads_parquet"
        )
    }

    def exact_reads = file(
        exact_reads_path,
        checkIfExists: true
    )


    // -------------------------------------------------------------
    // Stage05k frozen guide evidence
    // -------------------------------------------------------------

    def frozen_stage05k = file(
        params.diss_frozen_guide_evidence ?:
            "${frozen_dir}/cell_guide_evidence.tsv",
        checkIfExists: true
    )


    // -------------------------------------------------------------
    // Stage05l rescued reads
    // -------------------------------------------------------------

    def rescued_reads = recompute_spatial ? null : file(
        params.diss_rescue_parquet ?:
            "${rescue_dir}/rescue_reads_spatially_annotated.parquet",
        checkIfExists: true
    )


    // -------------------------------------------------------------
    // Stage05l cross-guide specificity
    // -------------------------------------------------------------

    def specificity = recompute_specificity ? null : file(
        params.diss_specificity_parquet ?:
            "${specificity_dir}/rescue_all_guide_distances.parquet",
        checkIfExists: true
    )


    // -------------------------------------------------------------
    // Stage05l guide QC
    // -------------------------------------------------------------

    def qc_evidence = file(
        "${qc_dir}/called_and_lost_call_evidence.parquet",
        checkIfExists: true
    )


    // -------------------------------------------------------------
    // Stage05l stability and calibration
    // -------------------------------------------------------------

    def identity = file(
        "${stability_dir}/call_identity_by_policy.tsv",
        checkIfExists: true
    )

    def fixed_cell_universe = file(
        "${stability_dir}/fixed_universe_cell_status.tsv",
        checkIfExists: true
    )


    // -------------------------------------------------------------
    // Stage05i DISS inputs
    // -------------------------------------------------------------

    def diss_transcripts = file(
        "${interoperability}/DISS_transcripts_final.parquet",
        checkIfExists: true
    )

    def diss_cell_metadata = file(
        "${interoperability}/DISS_cell_metadata.tsv.gz",
        checkIfExists: true
    )

    def diss_feature_metadata = file(
        "${interoperability}/DISS_feature_metadata.tsv",
        checkIfExists: true
    )

    def diss_target_counts = file(
        "${interoperability}/DISS_cell_target_counts.tsv.gz",
        checkIfExists: true
    )

    def diss_allele_counts = file(
        "${interoperability}/DISS_cell_allele_counts.tsv.gz",
        checkIfExists: true
    )


    // -------------------------------------------------------------
    // Python scripts
    // -------------------------------------------------------------

    def guide_export_script = file(
        "${projectDir}/bin/diss_final_guide_assignment_export.py",
        checkIfExists: true
    )

    def integration_script = file(
        "${projectDir}/bin/diss_guide_integration.py",
        checkIfExists: true
    )

    def audit_script = file(
        "${projectDir}/bin/diss_guide_rescue_evidence_audit.py",
        checkIfExists: true
    )

    def classifier_script = file(
        "${projectDir}/bin/diss_guide_family_classification.py",
        checkIfExists: true
    )

    def export_script = file(
        "${projectDir}/bin/diss_final_interoperability_exports.py",
        checkIfExists: true
    )


    // =============================================================
    // Process 1: Background-adjusted guide calling
    // =============================================================

    def guide_calling_inputs

    if (recompute_spatial) {

        def mismatch_input
        def per_well_fastqs = null

        if (recompute_mismatch ||
            recompute_specificity ||
            params.diss_run_manifest) {

            if (!params.diss_run_manifest && !params.diss_fastq_root) {
                error "Required parameter: --diss_fastq_root"
            }

            if (params.diss_run_manifest) {

                def run_manifest = file(
                    params.diss_run_manifest,
                    checkIfExists: true
                )

                per_well_fastqs = Channel.fromPath(
                    run_manifest,
                    checkIfExists: true
                )
                .splitCsv(header: true, sep: '\t')
                .collect()
                .flatMap { rows ->

                    if (rows.isEmpty()) {
                        error "DISS run manifest contains no FASTQs"
                    }

                    def wells = rows.collect { row ->
                        row.well?.toString()?.trim()
                    }

                    if (wells.any {
                        !it || !(it ==~ /[A-Za-z]+[0-9]+/)
                    }) {
                        error "Invalid or missing well in DISS run manifest"
                    }

                    if (wells.toSet().size() != rows.size()) {
                        error "Duplicate wells in DISS run manifest"
                    }

                    def paths = rows.collect { row ->
                        row.fastq?.toString()?.trim()
                    }

                    if (paths.any {
                        !it || !it.startsWith('/')
                    }) {
                        error (
                            "Stage18b.1 requires absolute FASTQ paths " +
                            "in the DISS run manifest"
                        )
                    }

                    if (paths.toSet().size() != rows.size()) {
                        error "Duplicate FASTQ paths in DISS run manifest"
                    }

                    if (pilot_regression &&
                        rows.size() != 12) {
                        error (
                            "B02 pilot regression requires 12 wells; " +
                            "found " + rows.size()
                        )
                    }

                    rows.sort { a, b ->
                        a.well.toString() <=> b.well.toString()
                    }.collect { row ->

                        def well = row.well.toString().trim()

                        [
                            [id: 'DISS', well: well],
                            file(
                                row.fastq.toString().trim(),
                                checkIfExists: true
                            )
                        ]
                    }
                }

            } else {

                if (!pilot_regression) {
                    error (
                        "Directory-based B02 FASTQ discovery is " +
                        "pilot-only; use --diss_run_manifest"
                    )
                }

                per_well_fastqs = Channel.fromPath(
                    "${params.diss_fastq_root}/Well*/*_B02_R1.fastq.gz",
                    checkIfExists: true
                )
                .collect()
                .flatMap { fastq_files ->

                    if (fastq_files.size() != 12) {
                        error (
                            "Expected 12 B02 FASTQs; found " +
                            fastq_files.size()
                        )
                    }

                    def well_ids = fastq_files.collect { fq ->
                        fq.parent.name.replaceFirst(/^Well/, '')
                    }

                    if (well_ids.toSet().size() != 12) {
                        error "Duplicate well identifiers in FASTQ inputs"
                    }

                    fastq_files.sort { a, b ->
                        a.toString() <=> b.toString()
                    }.collect { fq ->

                        def well = fq.parent.name.replaceFirst(/^Well/, '')

                        [
                            [id: 'DISS', well: well],
                            fq
                        ]
                    }
                }
            }
        }

        if (recompute_mismatch) {

            def scanner_script = file(
                "${projectDir}/bin/diss_guide_mismatch_rescue.py",
                checkIfExists: true
            )

            DISS_GUIDE_MISMATCH_RESCUE(
                per_well_fastqs,
                scanner_script,
                guide_manifest_loader,
                guide_manifest_file
            )

            def per_well_dirs =
                DISS_GUIDE_MISMATCH_RESCUE.out.per_well
                    .map { meta_out, well_dir -> well_dir }
                    .collect()

            def merge_script = file(
                "${projectDir}/bin/diss_merge_mismatch_rescue.py",
                checkIfExists: true
            )

            DISS_MERGE_MISMATCH_RESCUE(
                per_well_dirs,
                merge_script,
                pilot_regression,
                per_well_fastqs.count()
            )

            mismatch_input =
                DISS_MERGE_MISMATCH_RESCUE.out.merged

        } else {

            def mismatch_source = params.diss_mismatch_parquet ?:
                "${root}/stage05l_guide_mismatch_rescue/guide_matches_hamming_0_2.parquet"

            mismatch_input = Channel.value(
                file(mismatch_source, checkIfExists: true)
            )
        }

        def exact_matches = file(
            params.diss_exact_matches_tsv ?:
                "${root}/stage05k_additional_target_discovery/exact_matches.tsv",
            checkIfExists: true
        )

        // Explicit spatial input, with historical B02 fallback.
        def pilot_points_root = (
            "${root}/stage05k_cytocanvas_spatialdata/" +
            "OT_NIM_Teton_Atlas_LO_pilot_1_sgRNAs_cutsites_SNVs_v2.zarr/points"
        )

        def spatial_points_path = params.diss_spatial_points_root

        if (!spatial_points_path && pilot_regression) {
            spatial_points_path = pilot_points_root
        }

        if (!spatial_points_path) {
            error (
                "Non-pilot spatial analysis requires " +
                "--diss_spatial_points_root"
            )
        }

        def spatial_points_input = file(
            spatial_points_path,
            checkIfExists: true
        )

        // Match spatial wells to the same FASTQ inputs used by rescue.
        def expected_spatial_wells = Channel.value('')

        if (per_well_fastqs != null) {
            expected_spatial_wells = per_well_fastqs
                .map { meta_in, fastq_in ->
                    meta_in['well'].toString()
                }
                .collect()
                .map { wells ->
                    if (wells.toSet().size() != wells.size()) {
                        error "Duplicate spatial input well identifiers"
                    }

                    wells.sort().join(',')
                }
        }

        def spatial_script = file(
            "${projectDir}/bin/diss_rescue_spatial_validation.py",
            checkIfExists: true
        )

        DISS_RESCUE_SPATIAL_VALIDATION(
            mismatch_input.map { merged_mismatch ->
                [
                    meta,
                    merged_mismatch,
                    frozen_stage05k,
                    exact_matches
                ]
            },
            root.toString(),
            spatial_points_input,
            expected_spatial_wells,
            spatial_primer_tube,
            pilot_regression,
            spatial_script,
            guide_manifest_loader,
            guide_manifest_file
        )

        def spatial_output =
            DISS_RESCUE_SPATIAL_VALIDATION.out.annotated

        if (recompute_specificity) {

            def specificity_fastq_batch = per_well_fastqs
                .collect(flat: false)
                .map { entries ->

                    if (entries.isEmpty()) {
                        error "No specificity FASTQ inputs"
                    }

                    def ordered = entries.sort { a, b ->
                        a.get(0).get('well').toString() <=>
                            b.get(0).get('well').toString()
                    }

                    [
                        wells: ordered.collect {
                            it.get(0).get('well').toString()
                        },
                        files: ordered.collect {
                            it[1]
                        }
                    ]
                }

            def specificity_script = file(
                "${projectDir}/bin/diss_cross_guide_specificity.py",
                checkIfExists: true
            )

            def specificity_inputs = spatial_output
                .combine(mismatch_input)
                .combine(specificity_fastq_batch)
                .map {
                    meta_out, new_rescue, merged_mismatch, fastq_batch ->

                    [
                        meta_out,
                        merged_mismatch,
                        new_rescue,
                        frozen_stage05k,
                        fastq_batch.wells,
                        fastq_batch.files,
                        specificity_script,
                        guide_manifest_loader,
                        guide_manifest_file
                    ]
                }

            DISS_CROSS_GUIDE_SPECIFICITY(
                specificity_inputs
            )

            // Join by sample identity, not emission order.

            def spatial_keyed = spatial_output.map {
                meta_out, new_rescue ->

                [
                    meta_out.id,
                    meta_out,
                    new_rescue
                ]
            }

            def specificity_keyed =
                DISS_CROSS_GUIDE_SPECIFICITY.out.distances.map {
                    meta_out, new_specificity ->

                    [
                        meta_out.id,
                        new_specificity
                    ]
                }

            guide_calling_inputs = spatial_keyed
                .join(specificity_keyed)
                .map {
                    sample_id,
                    meta_out,
                    new_rescue,
                    new_specificity ->

                    [
                        meta_out,
                        exact_reads,
                        frozen_stage05k,
                        new_rescue,
                        new_specificity
                    ]
                }

        } else {

            guide_calling_inputs = spatial_output.map {
                meta_out, new_rescue ->

                [
                    meta_out,
                    exact_reads,
                    frozen_stage05k,
                    new_rescue,
                    specificity
                ]
            }
        }

    } else {

        guide_calling_inputs = Channel.value([
            meta,
            exact_reads,
            frozen_stage05k,
            rescued_reads,
            specificity
        ])
    }

    // Pass manifest-derived wells as a value so well-universe
    // changes invalidate background-calling task caching.
    def background_expected_wells = Channel.value('')

    if (params.diss_run_manifest) {
        def background_manifest_file = file(
            params.diss_run_manifest,
            checkIfExists: true
        )

        background_expected_wells = Channel.fromPath(
            background_manifest_file,
            checkIfExists: true
        )
            .splitCsv(header: true, sep: '\t')
            .collect()
            .map { rows ->
                if (rows.isEmpty()) {
                    error "Empty DISS run manifest"
                }

                def wells = rows.collect { row ->
                    def well = row.well?.toString()?.trim()
                    def fastq = row.fastq?.toString()?.trim()

                    if (!well || !fastq || well.contains(',')) {
                        error "Invalid well/FASTQ run manifest entry"
                    }

                    well
                }

                if (wells.toSet().size() != wells.size()) {
                    error "Duplicate wells in DISS run manifest"
                }

                wells.join(',')
            }
    }

    def background_calling_script = file(
        "${projectDir}/bin/diss_background_adjusted_guide_calling.py",
        checkIfExists: true
    )

    DISS_BACKGROUND_ADJUSTED_GUIDE_CALLING(
        guide_calling_inputs,
        background_calling_script,
        guide_manifest_loader,
        guide_manifest_file,
        background_expected_wells,
        pilot_regression
    )


    // -------------------------------------------------------------
    // Regenerated P0 and P3 evidence
    // -------------------------------------------------------------

    def final_guide_inputs =
        DISS_BACKGROUND_ADJUSTED_GUIDE_CALLING.out.primary_evidence.map {
            meta_out, p0_evidence, p3_evidence ->

            [
                meta_out,
                frozen_stage05k,
                p0_evidence,
                p3_evidence,
                qc_evidence,
                identity,
                fixed_cell_universe
            ]
        }


    // =============================================================
    // Process 2: Final guide assignment export
    // =============================================================

    DISS_FINAL_GUIDE_ASSIGNMENTS(
        final_guide_inputs,
        guide_export_script,
        guide_manifest_file,
        guide_manifest_loader,
        pilot_regression
    )


    // -------------------------------------------------------------
    // Shared final guide assignment outputs
    // -------------------------------------------------------------

    def guide_exports =
        DISS_FINAL_GUIDE_ASSIGNMENTS.out.guide_exports


    // =============================================================
    // Process 3: Guide integration
    // =============================================================

    def integration_inputs = guide_exports.map {
        meta_out, assignments, matrix, status, manifest ->

        [
            meta_out,
            diss_transcripts,
            diss_cell_metadata,
            assignments,
            status,
            manifest
        ]
    }

    DISS_GUIDE_INTEGRATION(
        integration_inputs,
        integration_script,
        pilot_regression
    )


    // =============================================================
    // Process 4: Rescue evidence audit
    // =============================================================

    def audit_inputs = guide_exports.map {
        meta_out, assignments, matrix, status, manifest ->

        [
            meta_out,
            assignments,
            matrix
        ]
    }

    DISS_GUIDE_RESCUE_AUDIT(
        audit_inputs,
        audit_script,
        pilot_regression
    )


    // =============================================================
    // Process 5: Guide family classification
    // =============================================================

    def integrated =
        DISS_GUIDE_INTEGRATION.out.integrated

    def classification_inputs = integrated.map {
        meta_out, transcripts, cells, assignments, guide_cells ->

        [
            meta_out,
            cells,
            assignments
        ]
    }

    DISS_GUIDE_FAMILY_CLASSIFICATION(
        classification_inputs,
        classifier_script,
        guide_manifest_file,
        guide_manifest_loader
    )


    // =============================================================
    // Process 6: Final interoperability exports
    // =============================================================

    // Convert metadata maps into scalar join keys.

    def integrated_keyed = integrated.map {
        meta_out, transcripts, cells, assignments, guide_cells ->

        [
            meta_out.id,
            meta_out,
            transcripts,
            cells,
            assignments,
            guide_cells
        ]
    }

    def audit_keyed =
        DISS_GUIDE_RESCUE_AUDIT.out.evidence.map {
            meta_out, evidence ->

            [
                meta_out.id,
                evidence
            ]
        }

    def classified_keyed =
        DISS_GUIDE_FAMILY_CLASSIFICATION.out.classified.map {
            meta_out, family, family_manifest ->

            [
                meta_out.id,
                family
            ]
        }


    // -------------------------------------------------------------
    // Join integrated, audit and classification outputs
    // -------------------------------------------------------------

    def final_export_inputs = integrated_keyed
        .join(audit_keyed)
        .join(classified_keyed)
        .map {
            sample_id,
            meta_out,
            transcripts,
            cells,
            assignments,
            guide_cells,
            evidence,
            family ->

            [
                meta_out,
                transcripts,
                cells,
                assignments,
                guide_cells,
                evidence,
                family,
                diss_feature_metadata,
                diss_cell_metadata,
                diss_target_counts,
                diss_allele_counts
            ]
        }


    DISS_FINAL_EXPORT(
        final_export_inputs,
        export_script,
        pilot_regression
    )

}
