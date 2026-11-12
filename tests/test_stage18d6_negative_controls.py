#!/usr/bin/env python3
"""Stage18d.6: non-destructive negative tests against the successful C03 run.

Run from the repository root, with the prs Python environment.
The source fixture and Nextflow results are read-only throughout.
"""

import argparse
import hashlib
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "bin"))

import diss_cross_guide_specificity as specificity  # noqa: E402
from diss_rescue_spatial_validation import (  # noqa: E402
    SPATIAL_COLUMNS,
    join_spatial,
    spatial_parts,
)


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def expect_error(name, callback, fragment):
    try:
        callback()
    except (ValueError, RuntimeError) as error:
        require(fragment.lower() in str(error).lower(),
                f"{name}: incorrect error: {error}")
        print(f"PASS: {name} rejected: {error}")
        return
    raise AssertionError(f"{name}: invalid input was accepted")


def assert_bad_call(name, command, fragment):
    result = subprocess.run(command, capture_output=True, text=True)
    output = result.stdout + "\n" + result.stderr
    require(result.returncode != 0, f"{name}: unexpectedly succeeded")
    require(fragment.lower() in output.lower(),
            f"{name}: expected {fragment!r}, got:\n{output[-4000:]}")
    print(f"PASS: {name} rejected")


def point_row(read_id="probe", well="X1", target="Unaligned"):
    return {
        "read_id": read_id, "well_id": well, "target_name": target,
        "target_index": 0, "label_Cell_global": 1,
        "label_Nuclear": 0, "is_nuclear": False, "tile_id": "tile1",
        "Xum": 11.0, "Yum": 20.0, "Zum": 0.0,
    }


def synthetic_spatial_join(tempdir, points_rows, match_ids):
    root = tempdir / "points"
    group = root / "X1-points-C03" / "points.parquet"
    group.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(points_rows, columns=SPATIAL_COLUMNS)
    frame.to_parquet(group / "part.0.parquet", index=False)
    matches = pd.DataFrame([
        {"well_id": "X1", "read_id": read_id,
         "guide": "MTOR_A_5", "construct": "MTOR_A",
         "guide_end": "5", "mismatch_count": 1}
        for read_id in match_ids
    ])
    parts = spatial_parts(
        tempdir, point_root=root, primer_tube="C03", expected_wells="X1"
    )
    return join_spatial(matches, parts, batch_size=128)[0]


def spatial_negative_controls(fixture, tempdir):
    points = fixture / "analysis" / "synthetic_C03.zarr" / "points"
    expect_error(
        "missing spatial well",
        lambda: spatial_parts(
            fixture / "analysis", point_root=points,
            primer_tube="C03", expected_wells="X1,X2,Y1,Z9",
        ),
        "spatial well mismatch",
    )

    duplicate = synthetic_spatial_join(
        tempdir / "dup", [point_row("dup"), point_row("dup")], ["dup"]
    )
    require(len(duplicate) == 1, "Duplicate spatial mapping multiplied reads")
    require(int(duplicate.iloc[0].spatial_match_count) == 2,
            "Duplicate mapping multiplicity not retained")
    require(not bool(duplicate.iloc[0].primary_rescue),
            "Duplicate spatial match allowed into primary rescue")
    require(duplicate.iloc[0].spatial_class == "DUPLICATE_SPATIAL_MATCH",
            "Duplicate mapping not classified")
    print("PASS: duplicate spatial mappings are excluded, not silently accepted")

    missing = synthetic_spatial_join(
        tempdir / "missing", [point_row("present")], ["absent"]
    )
    require(missing.iloc[0].spatial_class == "NO_SPATIAL_MATCH",
            "Missing read not classified")
    require(not bool(missing.iloc[0].primary_rescue),
            "Read without spatial match was rescued")
    print("PASS: absent spatial matches are excluded")

    annotated = synthetic_spatial_join(
        tempdir / "annotated", [point_row("annotated", target="OtherTarget")],
        ["annotated"],
    )
    require(annotated.iloc[0].rescue_status == "ALREADY_ANNOTATED",
            "Originally annotated read was not excluded")
    require(not bool(annotated.iloc[0].primary_rescue),
            "Originally annotated read was rescued")
    print("PASS: originally annotated mismatches are excluded")

    expect_error(
        "partition well mismatch",
        lambda: synthetic_spatial_join(
            tempdir / "wrong_well", [point_row("wrong", well="X2")],
            ["wrong"],
        ),
        "partition well mismatch",
    )


def mutated_distance_control(fixture, tempdir):
    """Exercise *sequence* ambiguity, not just a manually edited QC flag."""
    manifest = pd.read_csv(fixture / "alternative_guides.tsv", sep="\t")
    first = manifest.iloc[0].sequence_5to3
    # Two different guides are one mismatch from this synthetic candidate.
    candidate = list(first)
    candidate[3] = next(x for x in "ACGT" if x != candidate[3])
    candidate = "".join(candidate)
    second = list(candidate)
    second[11] = next(x for x in "ACGT" if x != second[11])
    second = "".join(second)
    other = manifest.index[manifest.target_id.eq("MAPT_B_5")]
    require(len(other) == 1, "Unexpected alternative manifest")
    manifest.loc[other[0], "sequence_5to3"] = second
    path = tempdir / "ambiguous_guides.tsv"
    manifest.to_csv(path, sep="\t", index=False)
    specificity.configure_guides(path)
    distances = specificity.distances_all_guides(candidate)
    close = {name for name, distance in zip(specificity.NAMES, distances)
             if distance <= 2}
    require(close == {"MTOR_A_5", "MAPT_B_5"},
            f"Ambiguous candidate not detected: {close}")
    print("PASS: genuinely ambiguous cross-construct sequence has two guides within 2")


def background_command(fixture, outputs, frozen, exact, rescue, spec, outdir):
    return [
        sys.executable, str(REPO / "bin/diss_background_adjusted_guide_calling.py"),
        "--exact", str(exact), "--frozen", str(frozen),
        "--rescue", str(rescue), "--specificity", str(spec),
        "--guide-manifest", str(fixture / "alternative_guides.tsv"),
        "--expected-wells", "X1,X2,Y1", "--outdir", str(outdir),
    ]


def background_negative_controls(fixture, outputs, tempdir):
    analysis = fixture / "analysis"
    exact = (analysis / "stage05k_cell_target_matrix"
             / "C03_annotated_reads_with_cell_assignment.parquet")
    frozen = analysis / "stage05k_final_guide_calls/cell_guide_evidence.tsv"
    rescue = outputs / "stage05l_rescue_validation/rescue_reads_spatially_annotated.parquet"
    spec = outputs / "stage05l_cross_guide_specificity/rescue_all_guide_distances.parquet"
    for path in [exact, frozen, rescue, spec]:
        require(path.is_file(), f"Missing positive-run input: {path}")
    before = {path: sha256(path) for path in [exact, frozen, rescue, spec]}

    original = pd.read_csv(frozen, sep="\t")
    changed = original.copy()
    changed.loc[0, "guide_reads"] += 1
    bad_counts = tempdir / "frozen_bad_count.tsv"
    changed.to_csv(bad_counts, sep="\t", index=False)
    assert_bad_call("tampered frozen P0 read count",
                    background_command(fixture, outputs, bad_counts, exact, rescue,
                                       spec, tempdir / "bad_count_result"),
                    "P0 read counts differ")

    changed = original.copy()
    candidates = changed.index[np.isfinite(pd.to_numeric(changed.binomial_q,
                                                         errors="coerce"))]
    require(len(candidates) > 0, "No finite P0 q-value to mutate")
    idx = candidates[0]
    q = float(changed.loc[idx, "binomial_q"])
    changed.loc[idx, "binomial_q"] = 0.123 if q != 0.123 else 0.321
    bad_q = tempdir / "frozen_bad_q.tsv"
    changed.to_csv(bad_q, sep="\t", index=False)
    assert_bad_call("tampered frozen P0 q-value",
                    background_command(fixture, outputs, bad_q, exact, rescue,
                                       spec, tempdir / "bad_q_result"),
                    "P0 binomial_q values differ")

    changed = original.copy()
    changed.loc[0, "well_id"] = "Z9"
    bad_well = tempdir / "frozen_bad_well.tsv"
    changed.to_csv(bad_well, sep="\t", index=False)
    assert_bad_call("unexpected well in frozen evidence",
                    background_command(fixture, outputs, bad_well, exact, rescue,
                                       spec, tempdir / "bad_well_result"),
                    "unexpected wells")

    duplicated = pd.read_parquet(exact)
    duplicated = pd.concat([duplicated, duplicated.iloc[[0]]], ignore_index=True)
    bad_exact = tempdir / "duplicate_exact.parquet"
    duplicated.to_parquet(bad_exact, index=False)
    assert_bad_call("duplicate exact-read key",
                    background_command(fixture, outputs, frozen, bad_exact, rescue,
                                       spec, tempdir / "bad_exact_result"),
                    "Exact reads contain repeated well/read IDs")

    spatial = pd.read_parquet(rescue)
    affected = spatial.loc[
        spatial.well_id.eq("X2") & spatial.cell_id.eq(2)
        & spatial.construct.eq("MTOR_A")
        & spatial.primary_rescue.fillna(False),
        "read_id",
    ].astype(str)
    require(len(affected) > 0, "No X2:2 MTOR_A rescued reads to challenge")
    original_spec = pd.read_parquet(spec)
    mask = original_spec.well_id.eq("X2") & original_spec.read_id.isin(affected)
    require(int(mask.sum()) == len(affected),
            "Specificity result IDs differ from spatially eligible rescued IDs")
    changed_spec = original_spec.copy()
    changed_spec.loc[mask, "unique_within_2"] = False
    bad_spec = tempdir / "injected_ambiguous_specificity.parquet"
    changed_spec.to_parquet(bad_spec, index=False)
    out = tempdir / "ambiguous_policy_result"
    command = background_command(fixture, outputs, frozen, exact, rescue, bad_spec, out)
    result = subprocess.run(command, capture_output=True, text=True)
    require(result.returncode == 0,
            f"P3 ambiguity test failed:\n{result.stdout}\n{result.stderr}")
    expected = {"P0_EXACT": 6, "P1_EXACT_D1": 7,
                "P2_EXACT_D1_D2": 7, "P3_SPECIFIC": 6}
    for policy, count in expected.items():
        evidence = pd.read_parquet(out / f"{policy}_cell_construct_evidence.parquet")
        require(int(evidence.guide_called.sum()) == count,
                f"{policy} changed unexpectedly under injected ambiguity")
    p3 = pd.read_parquet(out / "P3_SPECIFIC_cell_construct_evidence.parquet")
    weak = p3.loc[p3.well_id.eq("X2") & p3.cell_id.eq(2)
                  & p3.guide.eq("MTOR_A")]
    require(len(weak) == 1 and not bool(weak.iloc[0].guide_called),
            "P3 accepted X2:2 MTOR_A after rescued reads became nonspecific")
    print(f"PASS: {len(affected)} injected ambiguous reads removed from P3; P1/P2 unchanged")

    after = {path: sha256(path) for path in before}
    require(before == after, "One or more original scientific inputs were modified")
    print("PASS: all source evidence unchanged (SHA256)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fixture", type=Path,
                        default=Path("results/stage18d5_non_b02_fixture"))
    parser.add_argument("--outputs", type=Path,
                        default=Path("results/stage18d5_non_b02_nextflow"))
    args = parser.parse_args()
    fixture, outputs = args.fixture.resolve(), args.outputs.resolve()
    require((fixture / "expected_truth.json").is_file(), "Missing C03 fixture")
    require((outputs / "DISS_export_validation.tsv").is_file(),
            "Missing successful C03 Nextflow outputs")

    with tempfile.TemporaryDirectory(prefix="stage18d6_negative_") as directory:
        tmp = Path(directory)
        spatial_negative_controls(fixture, tmp)
        mutated_distance_control(fixture, tmp)
        background_negative_controls(fixture, outputs, tmp)
    print("\nSTAGE18D.6 NEGATIVE CONTROLS PASSED")


if __name__ == "__main__":
    main()
