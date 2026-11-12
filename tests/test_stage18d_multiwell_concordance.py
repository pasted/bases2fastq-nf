#!/usr/bin/env python3

"""Test frozen-guide concordance with repeated cell IDs across wells."""

import tempfile
from pathlib import Path

import pandas as pd

from diss_rescue_spatial_validation import construct_concordance


def test_multiwell_concordance():
    """Frozen-call membership must use the complete cell key."""

    frozen = pd.DataFrame([
        {
            "well_id": "X1",
            "cell_id": 1,
            "construct": "MTOR_A",
            "frozen_call_q05": True,
            "signature_5_reads": 2,
            "signature_3_reads": 0,
        },
        {
            "well_id": "X1",
            "cell_id": 1,
            "construct": "MAPT_B",
            "frozen_call_q05": False,
            "signature_5_reads": 0,
            "signature_3_reads": 0,
        },
        {
            "well_id": "X2",
            "cell_id": 1,
            "construct": "MAPT_B",
            "frozen_call_q05": False,
            "signature_5_reads": 0,
            "signature_3_reads": 0,
        },
    ])

    joined = pd.DataFrame([
        {
            "well_id": "X1",
            "cell_id": 1,
            "construct": "MTOR_A",
            "guide_end": "3",
            "mismatch_count": 1,
            "cellular_rescue": True,
        },
        {
            "well_id": "X1",
            "cell_id": 1,
            "construct": "MAPT_B",
            "guide_end": "5",
            "mismatch_count": 2,
            "cellular_rescue": True,
        },
        {
            "well_id": "X2",
            "cell_id": 1,
            "construct": "MAPT_B",
            "guide_end": "3",
            "mismatch_count": 1,
            "cellular_rescue": True,
        },
    ])

    with tempfile.TemporaryDirectory(
        prefix="diss_stage18d_multiwell_"
    ) as directory:
        outdir = Path(directory)

        construct_concordance(joined, frozen, outdir)

        result = pd.read_csv(
            outdir / "rescue_existing_call_concordance.tsv",
            sep="\t",
        )

        assert len(result) == 3
        assert not result.duplicated(
            ["well_id", "cell_id", "construct"]
        ).any()

        observed = {
            (row.well_id, row.cell_id, row.construct): (
                row.concordance,
                bool(row.cell_has_any_frozen_call),
            )
            for row in result.itertuples(index=False)
        }

        expected = {
            ("X1", 1, "MTOR_A"): (
                "SUPPORTS_CALLED_CONSTRUCT",
                True,
            ),
            ("X1", 1, "MAPT_B"): (
                "DIFFERENT_CONSTRUCT_IN_CALLED_CELL",
                True,
            ),
            ("X2", 1, "MAPT_B"): (
                "NO_FROZEN_CALL_IN_CELL",
                False,
            ),
        }

        assert observed == expected, (
            f"Incorrect multiwell concordance:\n"
            f"Observed: {observed}\n"
            f"Expected: {expected}"
        )

        print("PASS: X1 MTOR rescue supports frozen construct")
        print("PASS: X1 MAPT rescue identifies different construct")
        print("PASS: X2 cell 1 has no frozen guide call")
        print("PASS: repeated cell IDs do not cause cross-well leakage")
        print("PASS: all three concordance classifications correct")

    print()
    print("STAGE18D.4 MULTIWELL CONCORDANCE PASSED")


if __name__ == "__main__":
    test_multiwell_concordance()
