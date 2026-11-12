#!/usr/bin/env bash
# Stage18d.6: isolated, repeatable C03 regression including negative controls.
# Usage: bash tests/run_stage18d6_regression.sh [absolute-or-relative-run-dir]
set -Eeuo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$REPO"

ROOT="${1:-$REPO/results/stage18d6_regression}"
mkdir -p "$ROOT"
ROOT="$(cd "$ROOT" && pwd)"
FIXTURE="$ROOT/fixture"
REPEAT="$ROOT/fixture_repeat"
OUTPUTS="$ROOT/nextflow"
LOG="$ROOT/stage18d6_nextflow.log"
GENERATOR="tests/generate_stage18d5_non_b02_fixture.py"

command -v python >/dev/null || { echo "ERROR: python not found" >&2; exit 1; }
command -v nextflow >/dev/null || { echo "ERROR: nextflow not found" >&2; exit 1; }

if [[ ! -f "$FIXTURE/expected_truth.json" ]]; then
    if [[ -e "$FIXTURE" ]]; then
        echo "ERROR: partial fixture already exists: $FIXTURE" >&2
        exit 1
    fi
    python "$GENERATOR" --outdir "$FIXTURE"
fi

if [[ ! -f "$REPEAT/expected_truth.json" ]]; then
    if [[ -e "$REPEAT" ]]; then
        echo "ERROR: partial repeat fixture already exists: $REPEAT" >&2
        exit 1
    fi
    python "$GENERATOR" --outdir "$REPEAT"
fi

printf '\n=== Stage18d legacy contract regressions ===\n'
PYTHONPATH=bin python tests/test_stage18d_multiwell_concordance.py
PYTHONPATH=bin python tests/test_stage18d_non_b02_contracts.py
PYTHONPATH=bin python tests/test_stage18d_dynamic_family_counts.py

ANALYSIS="$FIXTURE/analysis"

printf '\n=== Stage18d.6 full C03 Nextflow execution ===\n'
nextflow -C conf/diss.config run main_diss.nf \
    --diss_analysis_root "$ANALYSIS" \
    --diss_exact_reads_parquet "$ANALYSIS/stage05k_cell_target_matrix/C03_annotated_reads_with_cell_assignment.parquet" \
    --diss_frozen_guide_evidence "$ANALYSIS/stage05k_final_guide_calls/cell_guide_evidence.tsv" \
    --diss_exact_matches_tsv "$ANALYSIS/stage05k_additional_target_discovery/exact_matches.tsv" \
    --diss_run_manifest "$FIXTURE/run_manifest.tsv" \
    --diss_guide_manifest "$FIXTURE/alternative_guides.tsv" \
    --diss_spatial_points_root "$ANALYSIS/synthetic_C03.zarr/points" \
    --diss_spatial_primer_tube C03 \
    --diss_recompute_mismatch true \
    --diss_recompute_spatial true \
    --diss_recompute_specificity true \
    --diss_pilot_regression false \
    --diss_outdir "$OUTPUTS" \
    -resume 2>&1 | tee "$LOG"

printf '\n=== Stage18d.6 independent positive oracle ===\n'
python tests/test_stage18d6_end_to_end.py \
    --fixture "$FIXTURE" \
    --repeat-fixture "$REPEAT" \
    --outputs "$OUTPUTS"

printf '\n=== Stage18d.6 failure/exclusion controls ===\n'
python tests/test_stage18d6_negative_controls.py \
    --fixture "$FIXTURE" \
    --outputs "$OUTPUTS"

printf '\nSTAGE18D.6 FULL REGRESSION PASSED\n'
printf 'Fixture: %s\n' "$FIXTURE"
printf 'Outputs: %s\n' "$OUTPUTS"
printf 'Nextflow log: %s\n' "$LOG"
