#!/usr/bin/env python3

import argparse
import gzip
from collections import Counter, defaultdict
from pathlib import Path

import pandas as pd

from diss_guide_manifest import load_guide_manifest


GUIDES = {}

GUIDE_LENGTH = 19

CONSTRUCT = {
    guide: guide.rsplit("_", 1)[0]
    for guide in GUIDES
}

GUIDE_END = {
    guide: guide.rsplit("_", 1)[1]
    for guide in GUIDES
}

# Historical Teton Atlas B02 scanner classification, distinct from the
# 364,323 frozen Stage05k guide-read records used by P0 statistical calling.
# These are pilot-specific regression fixtures, not production thresholds.
PILOT_EXPECTED = {
    "unique_d0": 365_281,
    "ambiguous_d0": 489,
    "unique_d1": 133_226,
    "ambiguous_d1": 81,
    "unique_d2": 99_737,
    "ambiguous_d2": 41,
}


def configure_guides(manifest_path):
    """Load the guide design and rebuild dependent lookups."""

    global GUIDES, CONSTRUCT, GUIDE_END

    GUIDES = load_guide_manifest(manifest_path)

    CONSTRUCT = {
        guide: guide.rsplit("_", 1)[0]
        for guide in GUIDES
    }

    GUIDE_END = {
        guide: guide.rsplit("_", 1)[1]
        for guide in GUIDES
    }

    if not all(
        len(sequence) == GUIDE_LENGTH
        for sequence in GUIDES.values()
    ):
        raise ValueError(
            "Unexpected guide sequence length"
        )

    print(
        f"Loaded {len(GUIDES)} guide targets "
        f"from {manifest_path}"
    )


def parse_args():

    parser = argparse.ArgumentParser(
        description=(
            "Stage05l substitution-only rescue of guide-derived reads "
            "using 19-nt Hamming distance."
        )
    )

    parser.add_argument(
        "--fastq-root",
        type=Path,
        default=Path(
            "../results/Teton_Atlas_LO_pilot_B02/"
            "bases2fastq/Samples"
        ),
    )

    parser.add_argument(
        "--outdir",
        type=Path,
        default=Path(
            "../results/Teton_Atlas_LO_pilot_B02/analysis/"
            "stage05l_guide_mismatch_rescue"
        ),
    )

    parser.add_argument(
        "--max-mismatches",
        type=int,
        default=2,
    )

    parser.add_argument(
        "--pilot-regression",
        action="store_true",
        help=(
            "Require the historical Teton Atlas B02 scanner counts "
            "(disabled by default for other datasets)."
        ),
    )

    parser.add_argument(
        "--fastq",
        type=Path,
        default=None,
        help=(
            "Explicit input FASTQ for one well. "
            "Requires --well. Intended for Nextflow execution."
        ),
    )

    parser.add_argument(
        "--well",
        default=None,
        help=(
            "Process only the specified well, e.g. A1. "
            "By default, process all 12 B02 wells."
        ),
    )

    parser.add_argument(
        "--guide-manifest",
        type=Path,
        required=True,
        help="TSV containing the DISS guide design.",
    )

    return parser.parse_args()


def reverse_complement(sequence):

    table = str.maketrans(
        "ACGTNacgtn",
        "TGCANtgcan",
    )

    return sequence.translate(table)[::-1]


def hamming_distance_limited(a, b, limit):

    """
    Return Hamming distance, stopping once distance exceeds limit.
    """

    distance = 0

    for x, y in zip(a, b):
        if x != y:
            distance += 1

            if distance > limit:
                return distance

    return distance


def mismatch_positions(window, guide):

    """
    Return 1-based mismatch positions.
    """

    return [
        i + 1
        for i, (a, b) in enumerate(zip(window, guide))
        if a != b
    ]


def iter_fastq(path):

    with gzip.open(path, "rt") as handle:

        while True:

            header = handle.readline()

            if not header:
                break

            sequence = handle.readline().strip().upper()
            plus = handle.readline()
            quality = handle.readline().strip()

            if not plus or not quality:
                raise ValueError(
                    f"Truncated FASTQ record in {path}"
                )

            read_id = header.strip().split()[0]

            if read_id.startswith("@"):
                read_id = read_id[1:]

            yield read_id, sequence


def discover_fastqs(root):

    fastqs = sorted(
        root.glob("Well*/*_B02_R1.fastq.gz")
    )

    if len(fastqs) != 12:
        raise ValueError(
            f"Expected 12 B02 FASTQs under {root}; "
            f"found {len(fastqs)}"
        )

    records = []

    for path in fastqs:

        well_dir = path.parent.name

        if not well_dir.startswith("Well"):
            raise ValueError(
                f"Unexpected well directory: {well_dir}"
            )

        well_id = well_dir.removeprefix("Well")

        records.append(
            (well_id, path)
        )

    return records


def prepare_targets():

    """
    Search both orientations.

    Each tuple:
        guide_name,
        strand,
        target_sequence
    """

    targets = []

    for guide_name, sequence in GUIDES.items():

        targets.append(
            (
                guide_name,
                "+",
                sequence,
            )
        )

        targets.append(
            (
                guide_name,
                "-",
                reverse_complement(sequence),
            )
        )

    return targets


def find_best_matches(sequence, targets, max_mismatches):

    """
    Search every 19-nt window of a read against all guide sequences
    in both orientations.

    Returns all matches tied at the minimum Hamming distance, provided
    that minimum distance <= max_mismatches.
    """

    if len(sequence) < GUIDE_LENGTH:
        return []

    best_distance = max_mismatches + 1
    best_matches = []

    for start in range(
        len(sequence) - GUIDE_LENGTH + 1
    ):

        window = sequence[
            start:start + GUIDE_LENGTH
        ]

        # Windows containing N are retained but will generally fail
        # unless still within the requested Hamming threshold.

        for guide_name, strand, target in targets:

            distance = hamming_distance_limited(
                window,
                target,
                min(
                    max_mismatches,
                    best_distance,
                ),
            )

            if distance > max_mismatches:
                continue

            if distance < best_distance:

                best_distance = distance

                best_matches = [
                    {
                        "guide": guide_name,
                        "strand": strand,
                        "start": start,
                        "window": window,
                        "target": target,
                        "distance": distance,
                    }
                ]

            elif distance == best_distance:

                best_matches.append(
                    {
                        "guide": guide_name,
                        "strand": strand,
                        "start": start,
                        "window": window,
                        "target": target,
                        "distance": distance,
                    }
                )

    return best_matches


def classify_best_matches(matches):

    """
    Collapse tied best matches.

    UNIQUE:
        all minimum-distance matches resolve to one guide identity.

    AMBIGUOUS:
        minimum-distance matches resolve to >1 guide identity.
    """

    if not matches:
        return None

    guides = sorted(
        {
            match["guide"]
            for match in matches
        }
    )

    best_distance = matches[0]["distance"]

    if len(guides) > 1:

        return {
            "assignment_status": "AMBIGUOUS",
            "mismatch_count": best_distance,
            "guides": ";".join(guides),
            "match": None,
        }

    guide = guides[0]

    same_guide_matches = [
        match
        for match in matches
        if match["guide"] == guide
    ]

    # If the same guide occurs more than once at equal best score,
    # retain the first location but record the multiplicity.

    match = same_guide_matches[0]

    positions = mismatch_positions(
        match["window"],
        match["target"],
    )

    return {
        "assignment_status": "UNIQUE",
        "mismatch_count": best_distance,
        "guides": guide,
        "match": match,
        "n_equal_best_locations": len(same_guide_matches),
        "mismatch_positions": positions,
    }


def scan_fastqs(fastqs, max_mismatches, outdir):

    targets = prepare_targets()

    rescued_rows = []
    ambiguous_rows = []

    summary = Counter()
    well_summary = defaultdict(Counter)
    guide_summary = defaultdict(Counter)
    mismatch_position_summary = defaultdict(Counter)

    print("=" * 100)
    print("STAGE05L GUIDE MISMATCH RESCUE")
    print("=" * 100)

    print("\nGuide targets")
    print("-" * 100)

    for guide, sequence in GUIDES.items():
        print(
            f"{guide:15s} "
            f"{CONSTRUCT[guide]:8s} "
            f"{GUIDE_END[guide]}' "
            f"{sequence}"
        )

    for well_id, fastq in fastqs:

        print("\n" + "-" * 100)
        print(f"{well_id}: {fastq}")
        print("-" * 100)

        n_reads = 0

        for read_id, sequence in iter_fastq(fastq):

            n_reads += 1
            summary["total_reads"] += 1
            well_summary[well_id]["total_reads"] += 1

            matches = find_best_matches(
                sequence,
                targets,
                max_mismatches,
            )

            classification = classify_best_matches(
                matches
            )

            if classification is None:

                summary["no_match_le2"] += 1
                well_summary[well_id]["no_match_le2"] += 1

                continue

            distance = classification[
                "mismatch_count"
            ]

            if classification[
                "assignment_status"
            ] == "AMBIGUOUS":

                summary[
                    f"ambiguous_d{distance}"
                ] += 1

                well_summary[well_id][
                    f"ambiguous_d{distance}"
                ] += 1

                ambiguous_rows.append(
                    {
                        "read_id": read_id,
                        "well_id": well_id,
                        "mismatch_count": distance,
                        "candidate_guides": classification[
                            "guides"
                        ],
                    }
                )

                continue

            match = classification["match"]
            guide = match["guide"]

            summary[
                f"unique_d{distance}"
            ] += 1

            well_summary[well_id][
                f"unique_d{distance}"
            ] += 1

            guide_summary[guide][
                f"unique_d{distance}"
            ] += 1

            for position in classification[
                "mismatch_positions"
            ]:

                mismatch_position_summary[guide][
                    position
                ] += 1

            rescued_rows.append(
                {
                    "read_id": read_id,
                    "well_id": well_id,
                    "guide": guide,
                    "construct": CONSTRUCT[guide],
                    "guide_end": GUIDE_END[guide],
                    "mismatch_count": distance,
                    "mismatch_positions": ";".join(
                        str(x)
                        for x in classification[
                            "mismatch_positions"
                        ]
                    ),
                    "read_guide_start_0based": match[
                        "start"
                    ],
                    "read_guide_start_1based": (
                        match["start"] + 1
                    ),
                    "strand": match["strand"],
                    "matched_window": match["window"],
                    "guide_sequence_oriented": match[
                        "target"
                    ],
                    "n_equal_best_locations": classification[
                        "n_equal_best_locations"
                    ],
                    "assignment_status": "UNIQUE",
                }
            )

        print(f"Reads scanned: {n_reads:,}")

        for distance in range(
            max_mismatches + 1
        ):

            print(
                f"  unique d={distance}: "
                f"{well_summary[well_id][f'unique_d{distance}']:,}"
            )

            print(
                f"  ambiguous d={distance}: "
                f"{well_summary[well_id][f'ambiguous_d{distance}']:,}"
            )

    return (
        rescued_rows,
        ambiguous_rows,
        summary,
        well_summary,
        guide_summary,
        mismatch_position_summary,
    )


def make_summary_table(summary, max_mismatches):

    rows = []

    for distance in range(
        max_mismatches + 1
    ):

        rows.append(
            {
                "mismatch_count": distance,
                "unique_reads": summary[
                    f"unique_d{distance}"
                ],
                "ambiguous_reads": summary[
                    f"ambiguous_d{distance}"
                ],
            }
        )

    return pd.DataFrame(rows)


def make_well_summary(
    well_summary,
    max_mismatches,
):

    rows = []

    for well_id in sorted(well_summary):

        counts = well_summary[well_id]

        row = {
            "well_id": well_id,
            "total_reads": counts["total_reads"],
            "no_match_le2": counts["no_match_le2"],
        }

        for distance in range(
            max_mismatches + 1
        ):

            row[
                f"unique_d{distance}"
            ] = counts[
                f"unique_d{distance}"
            ]

            row[
                f"ambiguous_d{distance}"
            ] = counts[
                f"ambiguous_d{distance}"
            ]

        rows.append(row)

    return pd.DataFrame(rows)


def make_guide_summary(
    guide_summary,
    max_mismatches,
):

    rows = []

    for guide in GUIDES:

        row = {
            "guide": guide,
            "construct": CONSTRUCT[guide],
            "guide_end": GUIDE_END[guide],
        }

        for distance in range(
            max_mismatches + 1
        ):

            row[
                f"unique_d{distance}"
            ] = guide_summary[guide][
                f"unique_d{distance}"
            ]

        rows.append(row)

    return pd.DataFrame(rows)


def make_mismatch_position_table(
    mismatch_position_summary,
):

    rows = []

    for guide in GUIDES:

        for position in range(
            1,
            GUIDE_LENGTH + 1,
        ):

            rows.append(
                {
                    "guide": guide,
                    "construct": CONSTRUCT[guide],
                    "guide_end": GUIDE_END[guide],
                    "position": position,
                    "mismatch_events": (
                        mismatch_position_summary[
                            guide
                        ][position]
                    ),
                }
            )

    return pd.DataFrame(rows)


def write_outputs(
    outdir,
    rescued_rows,
    ambiguous_rows,
    summary,
    well_summary,
    guide_summary,
    mismatch_position_summary,
    max_mismatches,
):

    outdir.mkdir(
        parents=True,
        exist_ok=True,
    )

    rescued = pd.DataFrame(
        rescued_rows
    )

    ambiguous = pd.DataFrame(
        ambiguous_rows
    )

    summary_df = make_summary_table(
        summary,
        max_mismatches,
    )

    well_df = make_well_summary(
        well_summary,
        max_mismatches,
    )

    guide_df = make_guide_summary(
        guide_summary,
        max_mismatches,
    )

    mismatch_df = make_mismatch_position_table(
        mismatch_position_summary
    )

    rescued.to_parquet(
        outdir / "guide_matches_hamming_0_2.parquet",
        index=False,
    )

    rescued.to_csv(
        outdir / "guide_matches_hamming_0_2.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    ambiguous.to_csv(
        outdir / "ambiguous_guide_matches.tsv.gz",
        sep="\t",
        index=False,
        compression="gzip",
    )

    summary_df.to_csv(
        outdir / "rescue_summary.tsv",
        sep="\t",
        index=False,
    )

    well_df.to_csv(
        outdir / "rescue_by_well.tsv",
        sep="\t",
        index=False,
    )

    guide_df.to_csv(
        outdir / "rescue_by_guide.tsv",
        sep="\t",
        index=False,
    )

    mismatch_df.to_csv(
        outdir / "rescue_by_mismatch_position.tsv",
        sep="\t",
        index=False,
    )

    return (
        rescued,
        ambiguous,
        summary_df,
        well_df,
        guide_df,
    )


def validate_read_accounting(summary, rescued, ambiguous, max_mismatches):

    """Ensure each scanned read is uniquely assigned, ambiguous, or unmatched."""

    unique_total = sum(
        summary[f"unique_d{distance}"]
        for distance in range(max_mismatches + 1)
    )
    ambiguous_total = sum(
        summary[f"ambiguous_d{distance}"]
        for distance in range(max_mismatches + 1)
    )
    accounted = unique_total + ambiguous_total + summary["no_match_le2"]

    if accounted != summary["total_reads"]:
        raise RuntimeError(
            f"Read accounting mismatch: {accounted:,} classified "
            f"but {summary['total_reads']:,} FASTQ reads scanned"
        )

    if len(rescued) != unique_total or len(ambiguous) != ambiguous_total:
        raise RuntimeError(
            "Output row counts do not match unique/ambiguous read totals"
        )


def validate_pilot_regression(summary):

    """Check pilot scanner totals, not the frozen Stage05k read count."""

    print("\n" + "=" * 100)
    print("HISTORICAL STAGE05L B02 REGRESSION")
    print("=" * 100)

    failures = []

    for key, expected in PILOT_EXPECTED.items():
        observed = summary[key]
        passed = observed == expected
        print(
            f"{key:16s} observed={observed:>10,d} "
            f"expected={expected:>10,d} "
            f"{'PASS' if passed else 'FAIL'}"
        )
        if not passed:
            failures.append(key)

    if failures:
        raise RuntimeError(
            "Stage05l pilot regression failed for: "
            + ", ".join(failures)
        )

    print("\nPASS: historical Stage05l scanner counts reproduced.")


def report(
    rescued,
    ambiguous,
    summary,
    outdir,
    max_mismatches,
):

    print("\n" + "=" * 100)
    print("SUMMARY")
    print("=" * 100)

    print(
        f"\nTotal FASTQ reads: "
        f"{summary['total_reads']:,}"
    )

    for distance in range(
        max_mismatches + 1
    ):

        print(
            f"Unique distance {distance}: "
            f"{summary[f'unique_d{distance}']:,}"
        )

        print(
            f"Ambiguous distance {distance}: "
            f"{summary[f'ambiguous_d{distance}']:,}"
        )

    print(
        f"No guide match <= {max_mismatches}: "
        f"{summary['no_match_le2']:,}"
    )

    candidate_rescue = sum(
        summary[f"unique_d{distance}"]
        for distance in range(
            1,
            max_mismatches + 1,
        )
    )

    print(
        f"\nCandidate unique rescue reads "
        f"(distance 1-{max_mismatches}): "
        f"{candidate_rescue:,}"
    )

    print(
        f"Ambiguous records written: "
        f"{len(ambiguous):,}"
    )

    print(
        f"\nOutput directory:\n{outdir}"
    )


def main():

    args = parse_args()

    configure_guides(args.guide_manifest)

    if args.max_mismatches != 2:
        raise ValueError(
            "This Stage05l implementation is currently validated "
            "for --max-mismatches 2."
        )

    if args.fastq is not None:

        if args.well is None:
            raise ValueError(
                "--fastq requires --well"
            )

        if not args.fastq.is_file():
            raise FileNotFoundError(args.fastq)

        fastqs = [
            (args.well, args.fastq)
        ]

    else:

        fastqs = discover_fastqs(
            args.fastq_root
        )

        if args.well is not None:

            fastqs = [
                (well_id, fastq)
                for well_id, fastq in fastqs
                if well_id == args.well
            ]

            if len(fastqs) != 1:
                raise ValueError(
                    f"Expected one FASTQ for well {args.well}; "
                    f"found {len(fastqs)}"
                )

    if args.pilot_regression and args.well is not None:
        raise ValueError(
            "--pilot-regression requires the complete "
            "12-well dataset"
        )

    (
        rescued_rows,
        ambiguous_rows,
        summary,
        well_summary,
        guide_summary,
        mismatch_position_summary,
    ) = scan_fastqs(
        fastqs,
        args.max_mismatches,
        args.outdir,
    )

    (
        rescued,
        ambiguous,
        summary_df,
        well_df,
        guide_df,
    ) = write_outputs(
        args.outdir,
        rescued_rows,
        ambiguous_rows,
        summary,
        well_summary,
        guide_summary,
        mismatch_position_summary,
        args.max_mismatches,
    )

    validate_read_accounting(
        summary,
        rescued,
        ambiguous,
        args.max_mismatches,
    )

    if args.pilot_regression:
        validate_pilot_regression(summary)

    report(
        rescued,
        ambiguous,
        summary,
        args.outdir,
        args.max_mismatches,
    )

    print("\nPASS")


if __name__ == "__main__":
    main()
