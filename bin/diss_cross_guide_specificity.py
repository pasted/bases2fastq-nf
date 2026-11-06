#!/usr/bin/env python3
"""Stage05l cross-guide sequence specificity, without changing frozen calls.

For every unique distance-1/2 match, scan the original B02 FASTQ read against
all 14 guides on both strands and at every 19-nt offset. Report the minimum
Hamming distance for EACH guide (not just the globally best guide). An N or
other non-ACGT base counts as a mismatch, exactly as in the original scanner.

Also evaluate how filtering multi-guide matches changes 5'/3' completion of
frozen Stage05k cell/construct calls. Only originally unaligned, spatially
assigned cellular reads contribute to pair-completion comparisons.
"""

import argparse
import csv
import gzip
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq

from diss_guide_manifest import load_guide_manifest

GUIDES = {}
LENGTH = 19
NAMES = list(GUIDES)
CODE = {"A": 0, "C": 1, "G": 2, "T": 3}
PAIR_MASK = sum(1 << (2 * i) for i in range(LENGTH))
FULL_MASK = (1 << (2 * LENGTH)) - 1


def rc(seq):
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def encode(seq):
    val = 0
    for ch in seq:
        val = (val << 2) | CODE[ch]
    return val


TARGETS = []


def configure_guides(manifest_path):
    """Load guide sequences and rebuild encoded matching targets."""

    global GUIDES, NAMES, TARGETS

    GUIDES = load_guide_manifest(manifest_path)
    NAMES = list(GUIDES)

    TARGETS = [
        (encode(sequence), encode(rc(sequence)))
        for sequence in GUIDES.values()
    ]

    assert len(NAMES) == len(TARGETS)

    print(
        f"Loaded {len(NAMES)} guide targets "
        f"from {manifest_path}",
        flush=True,
    )



def window_codes(seq):
    """Yield (two-bit code, unknown-base bitmask) for each overlapping window."""
    seq = seq.upper()
    val = 0
    unknown = 0
    for i, ch in enumerate(seq):
        val = ((val << 2) | CODE.get(ch, 0)) & FULL_MASK
        unknown = ((unknown << 2) | (1 if ch not in CODE else 0)) & PAIR_MASK
        if i >= LENGTH - 1:
            yield val, unknown


def distances_all_guides(seq):
    """Exact minimum per guide over all offsets and both strands."""
    result = [LENGTH + 1] * len(NAMES)
    for val, unknown in window_codes(seq):
        for j, (forward, reverse) in enumerate(TARGETS):
            if result[j] == 0:
                continue
            for target in (forward, reverse):
                xor = val ^ target
                mismatches = (((xor | (xor >> 1)) & PAIR_MASK) | unknown).bit_count()
                if mismatches < result[j]:
                    result[j] = mismatches
    return result


def self_test():
    for name, seq in GUIDES.items():
        d = distances_all_guides(seq)
        assert d[NAMES.index(name)] == 0, name
        assert distances_all_guides(rc(seq))[NAMES.index(name)] == 0
        assert distances_all_guides("NN" + seq + "AC")[NAMES.index(name)] == 0
    assert distances_all_guides("N" * LENGTH)[0] == LENGTH
    assert distances_all_guides("A" * (LENGTH - 1)) == [LENGTH + 1] * len(NAMES)


def iter_fastq(path):
    with gzip.open(path, "rt") as handle:
        while True:
            header = handle.readline()
            if not header:
                return
            seq = handle.readline().rstrip("\r\n")
            plus = handle.readline()
            quality = handle.readline()
            if not (plus and quality and header.startswith("@") and plus.startswith("+")):
                raise ValueError(f"Malformed FASTQ record in {path}: {header[:100]}")
            if len(seq) != len(quality.rstrip("\r\n")):
                raise ValueError(f"FASTQ sequence/quality length mismatch in {path}")
            yield header[1:].split()[0], seq


def write_tsv(df, path):
    df.to_csv(path, sep="\t", index=False)
    print(f"Wrote {path.name}: {len(df):,} rows", flush=True)


def require(df, cols, label):
    absent = sorted(set(cols) - set(df.columns))
    if absent:
        raise ValueError(f"{label} missing {absent}; available {list(df.columns)}")


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--analysis-root", type=Path, default=Path("../results/Teton_Atlas_LO_pilot_B02/analysis"))
    p.add_argument("--fastq-root", type=Path, default=Path("../results/Teton_Atlas_LO_pilot_B02/bases2fastq/Samples"))
    p.add_argument(
        "--fastq-map",
        type=Path,
        default=None,
        help="TSV mapping well identifiers to FASTQ paths.",
    )
    p.add_argument("--outdir", type=Path, default=None)
    p.add_argument("--progress-every", type=int, default=1000000)
    p.add_argument(
        "--guide-manifest",
        type=Path,
        required=True,
        help="TSV containing the DISS guide design.",
    )

    return p.parse_args()


def guide_matrix():
    rows = []
    for a in NAMES:
        for b in NAMES:
            vals = [sum(x != y for x, y in zip(GUIDES[a], seq)) for seq in (GUIDES[b], rc(GUIDES[b]))]
            rows.append({"guide_a": a, "guide_b": b, "min_reference_hamming_both_strands": min(vals)})
    return pd.DataFrame(rows)


def load_candidates(root):
    path = root / "stage05l_guide_mismatch_rescue/guide_matches_hamming_0_2.parquet"
    df = pd.read_parquet(path)
    require(df, ["well_id", "read_id", "guide", "mismatch_count"], "Stage05l matches")
    df = df.loc[df["mismatch_count"].isin([1, 2])].copy()
    df["well_id"] = df["well_id"].astype(str)
    df["read_id"] = df["read_id"].astype(str)
    if df.duplicated(["well_id", "read_id"]).any():
        raise ValueError("Stage05l candidate keys are not unique")
    if not df["guide"].isin(NAMES).all():
        raise ValueError("Unexpected guide in Stage05l matches")
    print(f"Loaded {len(df):,} unique distance-1/2 candidates", flush=True)
    return df


def load_fastq_inputs(fastq_root, fastq_map=None):
    """Return ordered (well, FASTQ path) pairs."""

    if fastq_map is None:
        # Historical B02 compatibility mode.
        paths = sorted(
            fastq_root.glob("Well*/*_B02_R1.fastq.gz")
        )

        entries = [
            (path.parent.name.removeprefix("Well"), path)
            for path in paths
        ]

    else:
        with Path(fastq_map).open(newline="") as handle:
            reader = csv.DictReader(
                handle,
                delimiter="\t",
            )

            if reader.fieldnames != ["well", "fastq"]:
                raise ValueError(
                    "FASTQ map requires columns: well, fastq"
                )

            rows = list(reader)

        entries = []

        for row in rows:
            well = (row["well"] or "").strip()
            filename = (row["fastq"] or "").strip()

            if not well or not filename:
                raise ValueError(
                    "Empty well or FASTQ path in FASTQ map"
                )

            entries.append((well, Path(filename)))

    if not entries:
        raise ValueError("No FASTQ inputs were found")

    wells = [well for well, _ in entries]

    if len(set(wells)) != len(wells):
        raise ValueError("Duplicate wells in FASTQ inputs")

    for well, path in entries:
        if not path.is_file():
            raise FileNotFoundError(
                f"{well}: FASTQ not found: {path}"
            )

    return sorted(entries, key=lambda item: item[0])


def process_fastqs(
    candidates,
    fastq_root,
    outdir,
    progress_every,
    fastq_map=None,
):
    """Compute specificity using explicit well-to-FASTQ inputs."""

    paths = load_fastq_inputs(fastq_root, fastq_map)

    wanted = {(str(row.well_id), str(row.read_id)): (str(row.guide), int(row.mismatch_count))
              for row in candidates[["well_id", "read_id", "guide", "mismatch_count"]].itertuples(index=False)}
    candidate_wells = set(candidates["well_id"])

    available_wells = {well for well, _ in paths}

    missing_wells = candidate_wells - available_wells

    if missing_wells:
        raise ValueError(
            f"Missing FASTQs for candidate wells: "
            f"{sorted(missing_wells)}"
        )
    writer = None
    found = set()
    n_fastq = 0
    n_processed = 0
    buffer = []
    outpath = outdir / "rescue_all_guide_distances.parquet"

    def flush():
        nonlocal writer, buffer
        if not buffer:
            return
        table = pa.Table.from_pandas(pd.DataFrame(buffer), preserve_index=False)
        if writer is None:
            writer = pq.ParquetWriter(outpath, table.schema, compression="zstd")
        writer.write_table(table)
        buffer = []

    for well, path in paths:
        # Wells without candidate reads are valid inputs.
        print(f"Scanning {well}: {path}", flush=True)
        well_found = 0
        for read_id, seq in iter_fastq(path):
            n_fastq += 1
            key = (well, read_id)
            original = wanted.get(key)
            if original is None:
                if progress_every > 0 and n_fastq % progress_every == 0:
                    print(f"  FASTQ records scanned: {n_fastq:,}; candidates: {n_processed:,}", flush=True)
                continue
            if key in found:
                raise ValueError(f"Duplicate FASTQ read key: {key}")
            found.add(key)
            well_found += 1
            best_guide, expected_distance = original
            distances = distances_all_guides(seq)
            minimum = min(distances)
            best_ids = [j for j, d in enumerate(distances) if d == minimum]
            if minimum != expected_distance or best_ids != [NAMES.index(best_guide)]:
                raise ValueError(
                    f"Stage05l matching disagreement for {key}: "
                    f"original {best_guide} d={expected_distance}, "
                    f"recomputed min={minimum}, best={[NAMES[j] for j in best_ids]}"
                )
            alternatives = [(d, NAMES[j]) for j, d in enumerate(distances) if NAMES[j] != best_guide]
            second_dist = min(d for d, _ in alternatives)
            second_names = sorted(name for d, name in alternatives if d == second_dist)
            plausible = [NAMES[j] for j, d in enumerate(distances) if d <= 2]
            best_construct = best_guide.rsplit("_", 1)[0]
            other_plausible = [name for name in plausible if name != best_guide]
            row = {
                "well_id": well, "read_id": read_id, "guide": best_guide,
                "construct": best_construct, "guide_end": best_guide.rsplit("_", 1)[1],
                "mismatch_count": expected_distance,
                "second_best_distance": second_dist,
                "second_best_guides": ";".join(second_names),
                "distance_margin": second_dist - minimum,
                "guides_within_2": len(plausible),
                "alternative_guides_within_2": ";".join(sorted(other_plausible)),
                "alternative_same_construct": any(n.rsplit("_", 1)[0] == best_construct for n in other_plausible),
                "cross_construct_ambiguity": any(n.rsplit("_", 1)[0] != best_construct for n in other_plausible),
                "unique_within_2": len(plausible) == 1,
            }
            row.update({f"distance_{name}": int(distances[j]) for j, name in enumerate(NAMES)})
            buffer.append(row)
            n_processed += 1
            if len(buffer) >= 5000:
                flush()
        print(f"  {well}: {well_found:,} candidate sequences retrieved", flush=True)
    flush()
    if writer is not None:
        writer.close()
    missing = set(wanted) - found
    if missing:
        sample = sorted(missing)[:10]
        raise ValueError(f"Missing {len(missing)} candidate FASTQ records; examples: {sample}")
    if n_processed != len(candidates):
        raise ValueError("Incomplete candidate scan")
    print(f"FASTQ scan complete: {n_fastq:,} reads, {n_processed:,} candidates", flush=True)
    return pd.read_parquet(outpath)


def pair_completion(root, outdir, distances):
    path = root / "stage05l_rescue_validation/rescue_reads_spatially_annotated.parquet"
    spatial = pd.read_parquet(path)
    require(spatial, ["well_id", "read_id", "cell_id", "construct", "guide_end", "cellular_rescue"], "Stage05l spatial annotation")
    spatial = spatial.loc[spatial["cellular_rescue"] & spatial["mismatch_count"].isin([1, 2])].copy()
    spatial["well_id"] = spatial["well_id"].astype(str)
    spatial["read_id"] = spatial["read_id"].astype(str)
    spatial = spatial.merge(
        distances[["well_id", "read_id", "unique_within_2", "distance_margin"]],
        on=["well_id", "read_id"], how="left", validate="one_to_one"
    )
    if spatial["unique_within_2"].isna().any():
        raise ValueError("Missing cross-guide specificity annotation for cellular rescue")
    frozen = pd.read_csv(root / "stage05k_final_guide_calls/cell_guide_evidence.tsv", sep="\t")
    require(frozen, ["well_id", "cell_id", "guide", "call_q05", "signature_5_reads", "signature_3_reads"], "frozen calls")
    frozen = frozen.loc[frozen["call_q05"].astype(str).str.lower().isin(["true", "1"])].copy()
    frozen = frozen.rename(columns={"guide": "construct"})
    frozen["well_id"] = frozen["well_id"].astype(str)
    frozen["cell_id"] = pd.to_numeric(frozen["cell_id"], errors="raise").astype("int64")
    spatial["cell_id"] = pd.to_numeric(spatial["cell_id"], errors="raise").astype("int64")
    keys = ["well_id", "cell_id", "construct"]
    if frozen.duplicated(keys).any():
        raise ValueError("Duplicate frozen called cell/construct keys")
    policies = {
        "P0_EXACT": lambda d: d.iloc[:0],
        "P1_D1_UNFILTERED": lambda d: d.loc[d["mismatch_count"].eq(1)],
        "P2_D1_UNIQUE_WITHIN_2": lambda d: d.loc[d["mismatch_count"].eq(1) & d["unique_within_2"]],
        "P3_D1_D2_UNFILTERED": lambda d: d,
        "P4_D1_D2_UNIQUE_WITHIN_2": lambda d: d.loc[d["unique_within_2"]],
        "P5_D1_D2_MARGIN_GE_2": lambda d: d.loc[d["distance_margin"].ge(2)],
    }
    detail = []
    for policy, selector in policies.items():
        selected = selector(spatial)
        counts = selected.groupby(keys + ["guide_end"], observed=True).size().unstack("guide_end", fill_value=0)
        counts = counts.rename(columns={"5": "rescued_5", "3": "rescued_3"}).reset_index()
        for col in ("rescued_5", "rescued_3"):
            if col not in counts:
                counts[col] = 0
        merged = frozen.merge(counts[keys + ["rescued_5", "rescued_3"]], on=keys, how="left", validate="one_to_one")
        for col in ("rescued_5", "rescued_3"):
            merged[col] = pd.to_numeric(merged[col], errors="coerce").fillna(0).astype("int64")
        baseline = merged["signature_5_reads"].gt(0) & merged["signature_3_reads"].gt(0)
        combined = (merged["signature_5_reads"] + merged["rescued_5"]).gt(0) & (merged["signature_3_reads"] + merged["rescued_3"]).gt(0)
        merged["policy"] = policy
        merged["exact_both"] = baseline
        merged["combined_both"] = combined
        merged["newly_completed"] = combined & ~baseline
        detail.append(merged[keys + ["policy", "exact_both", "combined_both", "newly_completed", "rescued_5", "rescued_3"]])
    detail = pd.concat(detail, ignore_index=True)
    summary = detail.groupby("policy", sort=False).agg(
        frozen_called_pairs=("combined_both", "size"),
        exact_both=("exact_both", "sum"),
        combined_both=("combined_both", "sum"),
        newly_completed=("newly_completed", "sum"),
    ).reset_index()
    by_construct = detail.groupby(["policy", "construct"], sort=False).agg(
        frozen_called_pairs=("combined_both", "size"),
        exact_both=("exact_both", "sum"),
        combined_both=("combined_both", "sum"),
        newly_completed=("newly_completed", "sum"),
    ).reset_index()
    write_tsv(summary, outdir / "rescue_pair_completion_by_specificity_policy.tsv")
    write_tsv(by_construct, outdir / "rescue_pair_completion_by_specificity_policy_construct.tsv")
    detail.to_parquet(outdir / "rescue_pair_completion_by_specificity_policy_detail.parquet", index=False)
    print(f"Wrote pair completion detail: {len(detail):,} rows", flush=True)


def main():
    args = parse_args()

    configure_guides(args.guide_manifest)
    root = args.analysis_root.resolve()
    outdir = (args.outdir or root / "stage05l_cross_guide_specificity").resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    self_test()
    write_tsv(guide_matrix(), outdir / "guide_pairwise_distance_matrix.tsv")
    candidates = load_candidates(root)
    distances = process_fastqs(
        candidates,
        args.fastq_root,
        outdir,
        args.progress_every,
        args.fastq_map,
    )
    for keys, name in [
        (["mismatch_count", "unique_within_2", "cross_construct_ambiguity"], "rescue_ambiguity_by_mismatch.tsv"),
        (["guide", "mismatch_count", "unique_within_2", "cross_construct_ambiguity"], "rescue_ambiguity_by_guide.tsv"),
        (["construct", "mismatch_count", "unique_within_2", "cross_construct_ambiguity"], "rescue_ambiguity_by_construct.tsv"),
    ]:
        write_tsv(distances.groupby(keys, dropna=False).size().rename("reads").reset_index(), outdir / name)
    write_tsv(distances.groupby(["mismatch_count", "distance_margin", "guides_within_2"], dropna=False).size().rename("reads").reset_index(), outdir / "rescue_guide_ambiguity.tsv")
    summary = pd.DataFrame([
        {"metric": "unique_distance_1_2", "count": len(distances)},
        {"metric": "unique_within_2", "count": int(distances["unique_within_2"].sum())},
        {"metric": "multiple_guides_within_2", "count": int((~distances["unique_within_2"]).sum())},
        {"metric": "cross_construct_ambiguity", "count": int(distances["cross_construct_ambiguity"].sum())},
        {"metric": "distance_margin_ge_2", "count": int(distances["distance_margin"].ge(2).sum())},
    ])
    write_tsv(summary, outdir / "rescue_specificity_summary.tsv")
    pair_completion(root, outdir, distances)
    print("Complete. All Stage05k and earlier Stage05l inputs remain unchanged.", flush=True)


if __name__ == "__main__":
    main()
