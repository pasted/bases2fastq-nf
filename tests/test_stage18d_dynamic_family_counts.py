#!/usr/bin/env python3

"""Verify legacy and alternative DISS gene-family count columns."""

import csv
import subprocess
import sys
import tempfile
from pathlib import Path

import pandas as pd


def make_alternative_manifest(path):
    mapping = {
        "PTK2B_A": ("MTOR_A", "MTOR"),
        "PTK2B_B": ("MAPT_B", "MAPT"),
        "PLCG2_A": ("APP_C", "APP"),
    }

    with Path("conf/diss_guides.tsv").open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames
        original = list(reader)

    assert columns is not None

    rows = []

    for source in original:
        if source["construct_id"] not in mapping:
            continue

        construct, gene = mapping[source["construct_id"]]
        row = source.copy()
        row["construct_id"] = construct
        row["gene"] = gene
        row["target_id"] = f"{construct}_{row['arm']}"
        rows.append(row)

    assert len(rows) == 6

    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=columns,
            delimiter="\t",
        )
        writer.writeheader()
        writer.writerows(rows)


def run_case(root, name, manifest, guides, expected_columns, expected_counts):
    case = root / name
    case.mkdir()

    cells = pd.DataFrame({
        "well": ["X1", "X2", "Y1"],
        "cell_id": [1, 1, 1],
        "primary_n_called": [2, 1, 0],
        "guide_annotation_state": [
            "GUIDE_EVIDENCE_CALLED",
            "GUIDE_EVIDENCE_CALLED",
            "NO_GUIDE_EVIDENCE",
        ],
    })

    assignments = pd.DataFrame([
        {
            "well": well,
            "cell_id": 1,
            "guide": guide,
            "stage05l_p3_called": True,
        }
        for well, guide in guides
    ])

    cells_path = case / "cells.parquet"
    assignments_path = case / "assignments.parquet"
    output = case / "output"

    cells.to_parquet(cells_path, index=False)
    assignments.to_parquet(assignments_path, index=False)

    subprocess.run(
        [
            sys.executable,
            "bin/diss_guide_family_classification.py",
            "--cells", str(cells_path),
            "--assignments", str(assignments_path),
            "--guide-manifest", str(manifest),
            "--outdir", str(output),
        ],
        check=True,
    )

    result = pd.read_parquet(
        output / "diss_cells_guide_family_classes.parquet"
    )

    observed_columns = [
        column
        for column in result.columns
        if column.startswith("n_")
    ]

    assert observed_columns == expected_columns
    assert len(result) == 3
    assert result["n_p3"].tolist() == [2, 1, 0]

    for column, values in expected_counts.items():
        assert result[column].tolist() == values, column

    assert result["guide_family_class"].iloc[0] == "MULTIPLE_MIXED"
    assert result["guide_family_class"].iloc[2] == "NO_GUIDE_EVIDENCE"

    print(f"PASS: {name} count columns")
    print(f"PASS: {name} count conservation")
    print(f"PASS: {name} family classification")


def main():
    with tempfile.TemporaryDirectory(prefix="diss_stage18d_family_") as tmp:
        root = Path(tmp)
        alternative = root / "alternative_guides.tsv"
        make_alternative_manifest(alternative)

        run_case(
            root,
            "b02",
            Path("conf/diss_guides.tsv").resolve(),
            [
                ("X1", "PTK2B_A"),
                ("X1", "PLCG2_A"),
                ("X2", "PLCG2_B"),
            ],
            ["n_p3", "n_plcg2", "n_ptk2b"],
            {
                "n_plcg2": [1, 1, 0],
                "n_ptk2b": [1, 0, 0],
            },
        )

        run_case(
            root,
            "alternative",
            alternative,
            [
                ("X1", "MTOR_A"),
                ("X1", "APP_C"),
                ("X2", "MAPT_B"),
            ],
            ["n_p3", "n_app", "n_mapt", "n_mtor"],
            {
                "n_app": [1, 0, 0],
                "n_mapt": [0, 1, 0],
                "n_mtor": [1, 0, 0],
            },
        )

    print()
    print("STAGE18D.3 DYNAMIC FAMILY COUNT TESTS PASSED")


if __name__ == "__main__":
    main()
