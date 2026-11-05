#!/usr/bin/env python3

import argparse
import csv
import gzip
from pathlib import Path

import pandas as pd


def parse_args():

    parser = argparse.ArgumentParser(
        description="Merge per-well DISS mismatch rescue results."
    )

    parser.add_argument(
        "--input-dir",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--outdir",
        type=Path,
        required=True,
    )

    parser.add_argument(
        "--expected-wells",
        type=int,
        default=12,
    )

    parser.add_argument(
        "--pilot-regression",
        action="store_true",
    )

    return parser.parse_args()


def main():

    args = parse_args()

    dirs = sorted(
        p for p in args.input_dir.glob("well_*")
        if p.is_dir()
    )

    if len(dirs) != args.expected_wells:
        raise ValueError(
            f"Expected {args.expected_wells} well directories; "
            f"found {len(dirs)}"
        )

    args.outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    frames = []
    summaries = []
    seen_wells = set()

    for directory in dirs:

        well = directory.name.removeprefix("well_")

        if well in seen_wells:
            raise ValueError(f"Duplicate well: {well}")

        seen_wells.add(well)

        parquet_path = (
            directory / "guide_matches_hamming_0_2.parquet"
        )

        summary_path = directory / "rescue_by_well.tsv"

        df = pd.read_parquet(parquet_path)

        if not df["well_id"].eq(well).all():
            raise ValueError(
                f"Incorrect well assignments in {parquet_path}"
            )

        if df.duplicated(["well_id", "read_id"]).any():
            raise ValueError(
                f"Duplicate read assignments in {parquet_path}"
            )

        well_summary = pd.read_csv(
            summary_path,
            sep="\t",
        )

        if len(well_summary) != 1:
            raise ValueError(
                f"Expected one summary row for {well}"
            )

        if not well_summary["well_id"].eq(well).all():
            raise ValueError(
                f"Incorrect well summary for {well}"
            )

        frames.append(df)
        summaries.append(well_summary)

        print(
            f"{well}: {len(df):,} unique assignments",
            flush=True,
        )

    columns = list(frames[0].columns)

    for frame in frames[1:]:
        if set(frame.columns) != set(columns):
            raise ValueError(
                "Per-well Parquet schemas differ"
            )

    merged = pd.concat(
        [frame[columns] for frame in frames],
        ignore_index=True,
    )

    if merged.duplicated(["well_id", "read_id"]).any():
        raise ValueError(
            "Duplicate well/read combinations after merging"
        )

    merged = merged.sort_values(
        ["well_id", "read_id"]
    ).reset_index(drop=True)

    merged.to_parquet(
        args.outdir / "guide_matches_hamming_0_2.parquet",
        index=False,
    )

    pd.concat(
        summaries,
        ignore_index=True,
    ).to_csv(
        args.outdir / "rescue_by_well.tsv",
        sep="\t",
        index=False,
    )

    ambiguous_count = 0
    header = None

    ambiguous_output = (
        args.outdir / "ambiguous_guide_matches.tsv.gz"
    )

    with gzip.open(
        ambiguous_output,
        "wt",
        newline="",
    ) as destination:

        writer = None

        for directory in dirs:

            source_path = (
                directory / "ambiguous_guide_matches.tsv.gz"
            )

            with gzip.open(
                source_path,
                "rt",
                newline="",
            ) as source:

                reader = csv.DictReader(
                    source,
                    delimiter="\t",
                )

                if not reader.fieldnames:
                    continue

                if header is None:
                    header = reader.fieldnames
                    writer = csv.DictWriter(
                        destination,
                        fieldnames=header,
                        delimiter="\t",
                    )
                    writer.writeheader()

                if reader.fieldnames != header:
                    raise ValueError(
                        f"Ambiguity schema differs: {source_path}"
                    )

                for row in reader:
                    writer.writerow(row)
                    ambiguous_count += 1

    print(f"Well count: {len(dirs)}")
    print(f"Unique assignments: {len(merged):,}")
    print(f"Ambiguous records: {ambiguous_count:,}")

    if args.pilot_regression:

        assert len(dirs) == 12
        assert len(merged) == 598_244
        assert ambiguous_count == 611

        print("PASS: Stage17a pilot aggregate totals")

    print("PASS: mismatch results merged")


if __name__ == "__main__":
    main()
