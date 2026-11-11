#!/usr/bin/env python3

"""Stage18d non-B02 guide-calling and spatial discovery smoke test."""

import csv
import tempfile
from pathlib import Path

import pandas as pd

import diss_background_adjusted_guide_calling as calling
from diss_guide_manifest import load_construct_manifest
from diss_rescue_spatial_validation import spatial_parts


WELLS = ("X1", "X2", "Y1")

CONSTRUCTS = {
    "PTK2B_A": ("MTOR_A", "MTOR"),
    "PTK2B_B": ("MAPT_B", "MAPT"),
    "PLCG2_A": ("APP_C", "APP"),
}

CELL_READS_PER_ARM = {
    "MTOR_A": 15,
    "MAPT_B": 2,
    "APP_C": 1,
}

BACKGROUND_READS_PER_ARM = 6

RESCUE_CASES = [
    ("X1", "MAPT_B", "3", 1, True),
    ("X1", "APP_C", "5", 2, False),
    ("X2", "MAPT_B", "5", 1, False),
    ("X2", "APP_C", "3", 2, True),
]


def create_manifest(path):
    with Path("conf/diss_guides.tsv").open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fieldnames = reader.fieldnames
        original = list(reader)

    assert fieldnames is not None

    rows = []

    for source in original:
        if source["construct_id"] not in CONSTRUCTS:
            continue

        construct, gene = CONSTRUCTS[source["construct_id"]]
        row = source.copy()

        row["construct_id"] = construct
        row["gene"] = gene
        row["target_id"] = f"{construct}_{row['arm']}"
        rows.append(row)

    assert len(rows) == 6

    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=fieldnames,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)

    constructs = load_construct_manifest(path)

    assert constructs == {"MTOR_A": "MTOR", "MAPT_B": "MAPT", "APP_C": "APP"}


def create_exact_reads(path):
    rows = []

    for well in WELLS:
        counter = 0

        for construct, cell_count in CELL_READS_PER_ARM.items():
            for arm in ("5", "3"):
                for cell_id, count in (
                    (1, cell_count),
                    (0, BACKGROUND_READS_PER_ARM),
                ):
                    for _ in range(count):
                        counter += 1

                        rows.append({
                            "well_id": well,
                            "read_id": f"{well}_exact_{counter:04d}",
                            "target_name": f"{construct}_{arm}",
                            "label_Cell_global": cell_id,
                            "is_nuclear": False,
                        })

    frame = pd.DataFrame(rows)
    frame.to_parquet(path, index=False)

    assert len(frame) == 216


def create_rescue_inputs(rescue_path, specificity_path):
    rescues = []
    specificity = []

    for index, case in enumerate(RESCUE_CASES, start=1):
        well, construct, arm, mismatch, unique = case
        read_id = f"{well}_rescue_{index:04d}"
        guide = f"{construct}_{arm}"

        rescues.append({
            "well_id": well,
            "read_id": read_id,
            "guide": guide,
            "construct": construct,
            "guide_end": arm,
            "mismatch_count": mismatch,
            "cell_id": 1,
            "is_nuclear": False,
            "primary_rescue": True,
            "rescue_status": "ELIGIBLE_UNALIGNED",
            "spatial_match_count": 1,
        })

        specificity.append({
            "well_id": well,
            "read_id": read_id,
            "guide": guide,
            "mismatch_count": mismatch,
            "unique_within_2": unique,
            "distance_margin": 1 if unique else 0,
        })

    pd.DataFrame(rescues).to_parquet(rescue_path, index=False)
    pd.DataFrame(specificity).to_parquet(
        specificity_path,
        index=False,
    )


def create_spatial_fixture(root):
    points = root / "alternative_run.zarr" / "points"

    for well in WELLS:
        partition_dir = (
            points
            / f"{well}-points-C03"
            / "points.parquet"
        )

        partition_dir.mkdir(parents=True)

        pd.DataFrame({
            "placeholder": [1],
        }).to_parquet(
            partition_dir / "part.0.parquet",
            index=False,
        )

    discovered = spatial_parts(
        root,
        point_root=points,
        primer_tube="C03",
        expected_wells=",".join(WELLS),
        pilot_regression=False,
    )

    assert len(discovered) == 3
    assert {well for well, _ in discovered} == set(WELLS)

    try:
        spatial_parts(
            root,
            point_root=points,
            primer_tube="C03",
            expected_wells="X1,X2,Z1",
            pilot_regression=False,
        )
    except ValueError as error:
        assert "Spatial well mismatch" in str(error)
    else:
        raise AssertionError("Missing spatial well was accepted")

    print("PASS: C03 spatial partition discovery")
    print("PASS: three-well spatial universe")
    print("PASS: missing spatial well rejected")


def test_background(root):
    manifest = root / "alternative_guides.tsv"
    exact_path = root / "exact.parquet"
    frozen_path = root / "frozen.tsv"
    rescue_path = root / "rescue.parquet"
    specificity_path = root / "specificity.parquet"
    output = root / "background_results"

    create_manifest(manifest)
    create_exact_reads(exact_path)
    create_rescue_inputs(rescue_path, specificity_path)

    calling.PILOT_REGRESSION = False
    calling.configure_guides(manifest)
    calling.configure_wells(
        ",".join(WELLS),
        pilot_regression=False,
    )

    calling.EXACT = exact_path
    calling.FROZEN = frozen_path
    calling.RESCUE = rescue_path
    calling.SPEC = specificity_path
    calling.OUT = output

    exact = calling.load_exact()
    p0, background = calling.make_matrix(exact)

    assert len(exact) == 216
    assert len(p0) == 9
    assert len(background) == 9
    assert int(p0.guide_called.sum()) == 3
    assert p0.both_signatures.all()

    mt = p0.loc[p0.guide == "MTOR_A"]

    assert mt.signature_5_reads.eq(15).all()
    assert mt.signature_3_reads.eq(15).all()
    assert mt.guide_reads.eq(30).all()
    assert mt.guide_called.all()

    frozen_columns = [
        "well_id",
        "cell_id",
        "guide",
        "guide_reads",
        "binomial_p",
        "binomial_q",
        "guide_called",
    ]

    p0[frozen_columns].to_csv(
        frozen_path,
        sep="\t",
        index=False,
    )

    calling.main()

    expected_totals = {
        "P0_EXACT": 108,
        "P1_EXACT_D1": 110,
        "P2_EXACT_D1_D2": 112,
        "P3_SPECIFIC": 110,
    }

    for policy, total in expected_totals.items():
        path = output / f"{policy}_cell_construct_evidence.parquet"
        frame = pd.read_parquet(path)

        assert len(frame) == 9, policy
        assert int(frame.guide_reads.sum()) == total, policy
        assert set(frame.guide) == set(CELL_READS_PER_ARM), policy

        print(f"PASS: {policy}, cellular reads={total}")

    p1 = pd.read_parquet(
        output / "P1_EXACT_D1_cell_construct_evidence.parquet"
    )
    p2 = pd.read_parquet(
        output / "P2_EXACT_D1_D2_cell_construct_evidence.parquet"
    )
    p3 = pd.read_parquet(
        output / "P3_SPECIFIC_cell_construct_evidence.parquet"
    )

    def reads(frame, well, guide):
        selected = frame.loc[
            frame.well_id.eq(well) & frame.guide.eq(guide),
            "guide_reads",
        ]

        assert len(selected) == 1

        return int(selected.iloc[0])

    assert reads(p1, "X1", "MAPT_B") == 5
    assert reads(p2, "X1", "APP_C") == 3
    assert reads(p3, "X1", "APP_C") == 2
    assert reads(p1, "X2", "MAPT_B") == 5
    assert reads(p3, "X2", "MAPT_B") == 4
    assert reads(p3, "X2", "APP_C") == 3

    print("PASS: exact-guide baseline")
    print("PASS: one-mismatch rescue")
    print("PASS: two-mismatch diagnostic policy")
    print("PASS: P3 rejects non-specific rescued reads")
    print("PASS: manifest-derived gene constructs")
    print("PASS: P0/frozen reference consistency")


def main():
    with tempfile.TemporaryDirectory(
        prefix="diss_stage18d_"
    ) as directory:
        root = Path(directory)

        test_background(root)
        create_spatial_fixture(root)

    print()
    print("STAGE18D.1 NON-B02 CONTRACT TESTS PASSED")


if __name__ == "__main__":
    main()
