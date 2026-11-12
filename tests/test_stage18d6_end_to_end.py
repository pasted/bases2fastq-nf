#!/usr/bin/env python3
"""Stage18d.6: independently verify C03 Nextflow outputs against fixture truth."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

KEY = ["well_id", "cell_id", "guide"]
POLICIES = ["P0_EXACT", "P1_EXACT_D1", "P2_EXACT_D1_D2", "P3_SPECIFIC"]


def require(condition, description):
    if not condition:
        raise AssertionError(description)
    print(f"PASS: {description}")


def keys(frame, columns=KEY):
    return set(map(tuple, frame[columns].itertuples(index=False, name=None)))


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_fixture_determinism(original, repeated):
    require((original / "expected_truth.json").read_bytes() ==
            (repeated / "expected_truth.json").read_bytes(),
            "fixture truth deterministic")
    require((original / "alternative_guides.tsv").read_bytes() ==
            (repeated / "alternative_guides.tsv").read_bytes(),
            "guide sequences deterministic")
    for well in ("X1", "X2", "Y1"):
        left = original / "fastqs" / f"Well{well}" / f"synthetic_{well}_C03_R1.fastq.gz"
        right = repeated / "fastqs" / f"Well{well}" / f"synthetic_{well}_C03_R1.fastq.gz"
        with gzip.open(left, "rt") as a, gzip.open(right, "rt") as b:
            require(a.read() == b.read(), f"{well} FASTQ records deterministic")
    root = "analysis/"
    frames = [
        ("stage05k_cell_target_matrix/C03_annotated_reads_with_cell_assignment.parquet", "parquet"),
        ("stage05k_final_guide_calls/cell_guide_evidence.tsv", "tsv"),
        ("stage05l_call_quality_assessment/called_and_lost_call_evidence.parquet", "parquet"),
        ("stage05l_call_stability_and_calibration/call_identity_by_policy.tsv", "tsv"),
        ("stage05l_call_stability_and_calibration/fixed_universe_cell_status.tsv", "tsv"),
        ("stage05i_interoperability_exports/DISS_transcripts_final.parquet", "parquet"),
    ]
    for relative, kind in frames:
        a, b = original / root / relative, repeated / root / relative
        reader = pd.read_parquet if kind == "parquet" else lambda path: pd.read_csv(path, sep="\t")
        pd.testing.assert_frame_equal(reader(a), reader(b), check_exact=True)
    print("PASS: scientific fixture tables reproducible")


def validate(fixture, outputs):
    truth = json.loads((fixture / "expected_truth.json").read_text())
    require(truth["wells"] == ["X1", "X2", "Y1"], "expected well universe")
    require(truth["constructs"] == ["MTOR_A", "MAPT_B", "APP_C"],
            "expected three-construct manifest")

    summary = pd.read_csv(outputs / "stage05l_background_adjusted_guide_calling"
                          / "stage05l_calling_summary.tsv", sep="\t")
    require(set(summary.policy) == set(POLICIES), "all guide calling policies executed")
    for policy in POLICIES:
        sub = summary.loc[summary.policy.eq(policy)]
        require(len(sub) == 1 and int(sub.iloc[0].called_pairs) ==
                truth["policy_calls"][policy], f"{policy} call count matches truth")
        evidence = pd.read_parquet(outputs / "stage05l_background_adjusted_guide_calling"
                                   / f"{policy}_cell_construct_evidence.parquet")
        require(len(evidence) == 21 and not evidence.duplicated(KEY).any(),
                f"{policy} complete three-guide matrix")
        require((evidence.guide_called == evidence.binomial_q.lt(0.05).fillna(False)).all(),
                f"{policy} BH q<0.05 call definition")
        if policy in ("P0_EXACT", "P3_SPECIFIC"):
            expected_name = "P0_calls" if policy == "P0_EXACT" else "P3_calls"
            expected = {tuple(row) for row in truth[expected_name]}
            observed = keys(evidence.loc[evidence.guide_called])
            require(observed == expected, f"{policy} exact call identities")

    frozen = pd.read_csv(fixture / "analysis/stage05k_final_guide_calls"
                         / "cell_guide_evidence.tsv", sep="\t")
    p0 = pd.read_parquet(outputs / "stage05l_background_adjusted_guide_calling"
                         / "P0_EXACT_cell_construct_evidence.parquet")
    combined = p0[KEY + ["guide_reads", "binomial_p", "binomial_q", "guide_called"]].merge(
        frozen[KEY + ["guide_reads", "binomial_p", "binomial_q", "guide_called"]],
        on=KEY, how="outer", validate="one_to_one", indicator=True,
        suffixes=("_observed", "_frozen"),
    )
    require(combined._merge.eq("both").all(), "frozen/P0 evidence keys preserved")
    for column in ("guide_reads", "guide_called"):
        require(combined[f"{column}_observed"].equals(combined[f"{column}_frozen"]),
                f"frozen P0 {column} conserved")
    for column in ("binomial_p", "binomial_q"):
        require(np.allclose(combined[f"{column}_observed"],
                            combined[f"{column}_frozen"], rtol=1e-8,
                            atol=1e-12, equal_nan=True),
                f"frozen P0 {column} conserved")

    assignments = pd.read_parquet(outputs / "DISS_guide_assignments_final.parquet")
    cells = pd.read_parquet(outputs / "DISS_cells_final.parquet")
    guide_cells = pd.read_parquet(outputs / "DISS_guide_cells_final.parquet")
    transcripts = pd.read_parquet(outputs / "DISS_transcripts_final.parquet")
    features = pd.read_csv(outputs / "DISS_features_final.tsv", sep="\t")

    require(len(assignments) == 7 and not assignments.duplicated(
        ["well", "cell_id", "guide"]).any(), "seven unique final assignments")
    require(len(cells) == 7 and not cells.duplicated(["well", "cell_id"]).any(),
            "seven unique DISS cells")
    require(len(guide_cells) == 7 and not guide_cells.duplicated(["well", "cell_id"]).any(),
            "seven unique guide cells")
    require(len(transcripts) == 17 and not transcripts.transcript_id.duplicated().any(),
            "seventeen lossless DISS transcripts")
    require(int(transcripts.cell_associated.sum()) == 14, "fourteen associated transcripts")
    require(set(transcripts.feature_id.dropna()).issubset(set(features.feature_id)),
            "transcript feature IDs defined")

    observed = keys(assignments.loc[assignments.stage05l_p3_called],
                    ["well", "cell_id", "guide"])
    expected = {tuple(row) for row in truth["P3_calls"]}
    require(observed == expected, "final P3 identities match independent truth")
    require(int(assignments.assignment_status.eq("CONSENSUS_CALL").sum()) == 6,
            "six consensus calls")
    rescued = assignments.loc[assignments.assignment_status.eq("RESCUED_CALL")]
    require(len(rescued) == 1 and keys(rescued, ["well", "cell_id", "guide"]) ==
            {("X2", 2, "MTOR_A")}, "one independently expected rescued call")
    require(int(assignments.assignment_status.eq("FROZEN_ONLY").sum()) == 0,
            "no unexpected frozen-only calls")
    require((assignments.guide_reads ==
             assignments.exact_reads + assignments.rescue_reads).all(),
            "assignment read-origin conservation")
    require(keys(assignments.loc[assignments.well.eq("X1") & assignments.cell_id.eq(1)],
                 ["well", "cell_id", "guide"]) == {("X1", 1, "MTOR_A")}
            and keys(assignments.loc[assignments.well.eq("X2") & assignments.cell_id.eq(1)],
                     ["well", "cell_id", "guide"]) == {("X2", 1, "APP_C")},
            "shared numerical cell IDs isolated by well")

    families = pd.read_csv(fixture / "alternative_guides.tsv", sep="\t")
    guide_to_gene = dict(zip(families.construct_id, families.gene))
    for row in cells.itertuples(index=False):
        called = assignments.loc[
            assignments.well.eq(row.well) & assignments.cell_id.eq(row.cell_id)
            & assignments.stage05l_p3_called
        ]
        require(int(row.n_p3) == len(called),
                f"{row.well}:{row.cell_id} P3 family count conserved")
        for gene in ("MTOR", "MAPT", "APP"):
            col = f"n_{gene.lower()}"
            require(col in cells.columns, f"dynamic family column {col} exists")
            require(int(getattr(row, col)) == int(called.guide.map(guide_to_gene).eq(gene).sum()),
                    f"{row.well}:{row.cell_id} {gene} count conserved")

    diss_no_guide = cells.loc[cells.well.eq("Y1") & cells.cell_id.eq(3)]
    require(len(diss_no_guide) == 1 and
            diss_no_guide.iloc[0].guide_annotation_state == "NO_GUIDE_EVIDENCE",
            "DISS-only cell has no guide evidence")
    require(transcripts.loc[~transcripts.cell_associated,
                            "guide_annotation_state"].isna().all(),
            "unassociated transcripts have no guide annotation")
    require(transcripts.loc[transcripts.cell_associated,
                            "well_cell_id"].notna().all(),
            "associated transcripts retain composite well-cell keys")

    original = fixture / "analysis/stage05i_interoperability_exports"
    for src, dst in [
        ("DISS_cell_target_counts.tsv.gz", "DISS_cell_target_counts_final.tsv.gz"),
        ("DISS_cell_allele_counts.tsv.gz", "DISS_cell_allele_counts_final.tsv.gz"),
    ]:
        require(sha256(original / src) == sha256(outputs / dst),
                f"{dst} byte identical to Stage05i source")
    require((outputs / "DISS_export_manifest.json").is_file() and
            (outputs / "DISS_export_validation.tsv").is_file(),
            "final interoperability manifest and validation report present")
    print("\nSTAGE18D.6 END-TO-END TRUTH VALIDATION PASSED")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=Path,
                        default=Path("results/stage18d5_non_b02_fixture"))
    parser.add_argument("--outputs", type=Path,
                        default=Path("results/stage18d5_non_b02_nextflow"))
    parser.add_argument("--repeat-fixture", type=Path, default=None,
                        help="Optional separately generated fixture for deterministic comparison")
    args = parser.parse_args()
    fixture, outputs = args.fixture.resolve(), args.outputs.resolve()
    if args.repeat_fixture is not None:
        check_fixture_determinism(fixture, args.repeat_fixture.resolve())
    validate(fixture, outputs)


if __name__ == "__main__":
    main()
