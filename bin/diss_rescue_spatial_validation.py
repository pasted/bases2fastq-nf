#!/usr/bin/env python3
"""Validate Stage05l unique guide matches against frozen Stage05k B02 spatial points.

Read-only with respect to Stage05k and the original Stage05l mismatch scan.
Primary rescue = unique distance 1/2, spatially unique, originally Unaligned.
No new statistical calls are made; frozen Stage05k call_q05 is retained.
"""

import argparse
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
import pyarrow.parquet as pq

from diss_guide_manifest import load_guide_manifest

RUN_NAME = "OT_NIM_Teton_Atlas_LO_pilot_1_sgRNAs_cutsites_SNVs_v2"
def load_spatial_guide_lookup(manifest_path):
    """Return target_id -> (construct_id, arm) mappings."""

    targets = load_guide_manifest(manifest_path)

    return {
        target_id: (
            target_id.rsplit("_", 1)[0],
            target_id.rsplit("_", 1)[1],
        )
        for target_id in targets
    }


SPATIAL_COLUMNS = [
    "read_id", "well_id", "target_name", "target_index", "label_Cell_global",
    "label_Nuclear", "is_nuclear", "tile_id", "Xum", "Yum", "Zum",
]


def log(message):
    print(message, flush=True)


def require_columns(df, columns, description):
    missing = sorted(set(columns) - set(df.columns))
    if missing:
        raise ValueError(f"{description} missing {missing}; available: {list(df.columns)}")


def read_tsv(path):
    return pd.read_csv(path, sep="\t", low_memory=False)


def normalise_well(df, description):
    if "well_id" not in df.columns and "well" in df.columns:
        df = df.rename(columns={"well": "well_id"})
    require_columns(df, ["well_id", "read_id"], description)
    df["well_id"] = df["well_id"].astype("string")
    df["read_id"] = df["read_id"].astype("string")
    return df


def save_tsv(df, path):
    df.to_csv(path, sep="\t", index=False)
    log(f"Wrote {path.name}: {len(df):,} rows")


def load_matches(path, guides):
    df = normalise_well(pd.read_parquet(path), "Stage05l matches")
    if "guide" not in df.columns and "target_name" in df.columns:
        df = df.rename(columns={"target_name": "guide"})
    require_columns(df, ["guide", "mismatch_count"], "Stage05l matches")
    df["guide"] = df["guide"].astype("string")
    df["mismatch_count"] = pd.to_numeric(df["mismatch_count"], errors="raise")
    if not df["mismatch_count"].isin([0, 1, 2]).all():
        raise ValueError("Unexpected mismatch_count outside 0, 1, 2")
    unknown = sorted(set(df["guide"].dropna()) - set(guides))
    if unknown:
        raise ValueError(f"Unknown guide names: {unknown}")
    if df[["well_id", "read_id"]].isna().any().any():
        raise ValueError("Null read_id or well_id in Stage05l matches")
    if df.duplicated(["well_id", "read_id"]).any():
        raise ValueError("Stage05l unique matches contain duplicate well/read IDs")
    df["construct"] = df["guide"].map(lambda x: guides[x][0])
    df["guide_end"] = df["guide"].map(lambda x: guides[x][1])
    return df


def load_frozen_evidence(path):
    df = read_tsv(path)
    require_columns(
        df, ["well_id", "cell_id", "guide", "signature_5_reads",
             "signature_3_reads", "call_q05"], "Frozen Stage05k evidence"
    )
    df = df.rename(columns={"guide": "construct", "call_q05": "frozen_call_q05"})
    df["well_id"] = df["well_id"].astype("string")
    df["cell_id"] = pd.to_numeric(df["cell_id"], errors="raise").astype("int64")
    for col in ("signature_5_reads", "signature_3_reads"):
        df[col] = pd.to_numeric(df[col], errors="raise").astype("int64")
    raw = df["frozen_call_q05"].astype("string").str.lower()
    if not raw.isin(["true", "false", "1", "0"]).all():
        raise ValueError("Unrecognised frozen call_q05 boolean values")
    df["frozen_call_q05"] = raw.isin(["true", "1"])
    if df.duplicated(["well_id", "cell_id", "construct"]).any():
        raise ValueError("Frozen evidence has duplicate well/cell/construct rows")
    return df


def spatial_parts(
    analysis_root,
    point_root=None,
    primer_tube="B02",
    expected_wells="",
    pilot_regression=False,
):
    """Discover spatial Parquet partitions and validate well coverage."""

    if point_root is None:
        point_root = (
            Path(analysis_root)
            / "stage05k_cytocanvas_spatialdata"
            / f"{RUN_NAME}.zarr"
            / "points"
        )

    point_root = Path(point_root)

    if not point_root.is_dir():
        raise FileNotFoundError(
            f"Spatial points directory not found: {point_root}"
        )

    if not primer_tube or not primer_tube.isalnum():
        raise ValueError(
            f"Invalid spatial primer tube: {primer_tube!r}"
        )

    suffix = f"-points-{primer_tube}"

    groups = sorted(
        path
        for path in point_root.glob(f"*{suffix}")
        if path.is_dir()
    )

    if not groups:
        raise RuntimeError(
            f"No {primer_tube} spatial point groups in {point_root}"
        )

    observed_wells = [
        group.name.removesuffix(suffix)
        for group in groups
    ]

    if any(not well for well in observed_wells):
        raise ValueError("Empty spatial well identifier")

    if len(set(observed_wells)) != len(observed_wells):
        raise ValueError("Duplicate spatial well identifiers")

    if expected_wells:
        expected = [
            well.strip()
            for well in expected_wells.split(",")
        ]

        if any(not well for well in expected):
            raise ValueError("Empty expected well identifier")

        if len(set(expected)) != len(expected):
            raise ValueError("Duplicate expected well identifiers")

        missing = sorted(set(expected) - set(observed_wells))
        extra = sorted(set(observed_wells) - set(expected))

        if missing or extra:
            raise ValueError(
                f"Spatial well mismatch: "
                f"missing={missing}, extra={extra}"
            )

    result = []

    for group, well in zip(groups, observed_wells):
        parts = sorted(
            (group / "points.parquet").glob("part.*.parquet")
        )

        if not parts:
            raise RuntimeError(
                f"No spatial Parquet partitions for {well}"
            )

        result.extend((well, path) for path in parts)

    if pilot_regression:
        if primer_tube != "B02":
            raise ValueError(
                "Historical pilot regression requires B02"
            )

        if len(groups) != 12:
            raise RuntimeError(
                f"Historical pilot requires 12 groups; "
                f"found {len(groups)}"
            )

        if len(result) != 282:
            raise RuntimeError(
                f"Historical pilot requires 282 partitions; "
                f"found {len(result)}"
            )

    log(
        f"Spatial discovery: {len(groups)} wells, "
        f"{len(result)} partitions, primer tube {primer_tube}"
    )

    return result


def join_spatial(matches, parts, batch_size):
    # Membership lookup is well-specific. Scan one batch at a time, retaining only
    # matching rows; never load the complete 18.97M-row point universe.
    keys_by_well = {
        well: set(group["read_id"].astype(str))
        for well, group in matches.groupby("well_id", observed=True)
    }
    fragments = []
    point_rows = Counter()
    found_rows = Counter()
    for number, (well, path) in enumerate(parts, 1):
        pf = pq.ParquetFile(path)
        absent = set(SPATIAL_COLUMNS) - set(pf.schema_arrow.names)
        if absent:
            raise ValueError(f"{path} missing spatial columns: {sorted(absent)}")
        ids = keys_by_well.get(well, set())
        point_rows[well] += pf.metadata.num_rows
        if not ids:
            continue
        for batch in pf.iter_batches(batch_size=batch_size, columns=SPATIAL_COLUMNS):
            frame = batch.to_pandas()
            selected = frame.loc[frame["read_id"].isin(ids)].copy()
            if selected.empty:
                continue
            if not selected["well_id"].eq(well).all():
                raise ValueError(f"Partition well mismatch: {path}")
            fragments.append(selected)
            found_rows[well] += len(selected)
        if number % 25 == 0:
            log(f"Scanned {number}/{len(parts)} partitions")
    spatial = pd.concat(fragments, ignore_index=True) if fragments else pd.DataFrame(columns=SPATIAL_COLUMNS)
    spatial["well_id"] = spatial["well_id"].astype("string")
    spatial["read_id"] = spatial["read_id"].astype("string")
    duplicates = spatial.duplicated(["well_id", "read_id"], keep=False)
    spatial["spatial_match_count"] = (
        spatial.groupby(["well_id", "read_id"])["read_id"].transform("size")
    ) if len(spatial) else pd.Series(dtype="int64")
    log(f"Matched {len(spatial):,} spatial rows; duplicate-key rows: {duplicates.sum():,}")
    # Keep a single spatial row per key for diagnostics, but mark non-unique
    # mappings ineligible for rescue. Do not silently count duplicates.
    spatial = spatial.drop_duplicates(["well_id", "read_id"], keep="first")
    joined = matches.merge(
        spatial, on=["well_id", "read_id"], how="left", validate="one_to_one",
        indicator="spatial_join"
    )
    joined["spatial_match_count"] = joined["spatial_match_count"].fillna(0).astype("int64")
    joined["cell_id"] = pd.to_numeric(joined["label_Cell_global"], errors="coerce").astype("Int64")
    joined["original_target"] = joined["target_name"].astype("string")
    valid = joined["spatial_match_count"].eq(1)
    unaligned = joined["original_target"].eq("Unaligned").fillna(False)
    cellular = joined["cell_id"].gt(0).fillna(False)
    nuclear = joined["is_nuclear"].eq(True).fillna(False)
    joined["spatial_class"] = np.select(
        [joined["spatial_match_count"].eq(0), joined["spatial_match_count"].gt(1),
         joined["cell_id"].isna(), cellular & nuclear, cellular, joined["cell_id"].eq(0).fillna(False)],
        ["NO_SPATIAL_MATCH", "DUPLICATE_SPATIAL_MATCH", "MISSING_CELL_LABEL",
         "NUCLEAR", "CELL_NON_NUCLEAR", "EXTRACELLULAR"],
        default="INVALID_CELL_LABEL"
    )
    joined["rescue_status"] = np.select(
        [joined["mismatch_count"].eq(0), ~valid,
         ~unaligned, joined["cell_id"].isna()],
        ["EXACT_BASELINE", "INVALID_SPATIAL_MAPPING",
         "ALREADY_ANNOTATED", "MISSING_CELL_LABEL"],
        default="ELIGIBLE_UNALIGNED"
    )
    joined["primary_rescue"] = joined["mismatch_count"].isin([1, 2]) & valid & unaligned
    joined["cellular_rescue"] = joined["primary_rescue"] & cellular
    return joined, point_rows, found_rows


def count_table(df, group_cols, value="read_id"):
    return df.groupby(group_cols, dropna=False, observed=True).agg(reads=(value, "size")).reset_index()


def exact_reconciliation(matches, exact_path, outdir):
    if not exact_path.exists():
        log(f"Skipping exact reconciliation: missing {exact_path}")
        return
    original = normalise_well(read_tsv(exact_path), "Stage05k exact matches")
    if "target_name" in original.columns:
        original = original.rename(columns={"target_name": "guide"})
    require_columns(original, ["guide"], "Stage05k exact matches")
    k = original[["well_id", "read_id", "guide"]].drop_duplicates()
    l = matches.loc[matches["mismatch_count"].eq(0), ["well_id", "read_id", "guide"]].drop_duplicates()
    comparison = k.merge(l, on=["well_id", "read_id", "guide"], how="outer", indicator=True)
    report = comparison.groupby("_merge", observed=False).size().rename("assignments").reset_index()
    save_tsv(report, outdir / "exact_match_reconciliation.tsv")
    save_tsv(
        comparison.loc[comparison["_merge"].ne("both")],
        outdir / "exact_match_discrepancies.tsv"
    )
    if (comparison["_merge"] == "right_only").any():
        raise RuntimeError("Stage05l contains distance-0 read-guide assignments absent from Stage05k")


def construct_concordance(joined, frozen, outdir):
    # Only eligible, cellular, mismatch-1/2 reads are included in this
    # exploratory concordance. Calls remain frozen and are never recalculated.
    eligible = joined.loc[joined["cellular_rescue"]].copy()
    eligible["cell_id"] = eligible["cell_id"].astype("int64")
    keys = ["well_id", "cell_id", "construct"]
    counts = (
        eligible.groupby(keys + ["guide_end", "mismatch_count"], observed=True)
        .size().rename("reads").reset_index()
    )
    save_tsv(counts, outdir / "rescue_cell_construct_guide_end_counts.tsv")
    if counts.empty:
        rescue_counts = pd.DataFrame(columns=keys + ["rescue_5_reads", "rescue_3_reads", "rescue_d1_reads", "rescue_d2_reads"])
    else:
        wide_end = counts.pivot_table(
            index=keys, columns="guide_end", values="reads", aggfunc="sum", fill_value=0
        ).rename(columns={"5": "rescue_5_reads", "3": "rescue_3_reads"})
        wide_dist = counts.pivot_table(
            index=keys, columns="mismatch_count", values="reads", aggfunc="sum", fill_value=0
        ).rename(columns={1: "rescue_d1_reads", 2: "rescue_d2_reads"})
        rescue_counts = wide_end.join(wide_dist, how="outer").reset_index()
        for col in ("rescue_5_reads", "rescue_3_reads", "rescue_d1_reads", "rescue_d2_reads"):
            if col not in rescue_counts.columns:
                rescue_counts[col] = 0
        rescue_counts = rescue_counts[keys + ["rescue_5_reads", "rescue_3_reads", "rescue_d1_reads", "rescue_d2_reads"]]
    annotated = rescue_counts.merge(
        frozen[keys + ["frozen_call_q05", "signature_5_reads", "signature_3_reads"]],
        on=keys, how="left", validate="one_to_one", indicator="frozen_evidence_join"
    )
    annotated["frozen_call_q05"] = annotated["frozen_call_q05"].fillna(False).astype(bool)
    # Cell IDs are unique only within their respective wells.
    # Frozen-call membership must use the composite cell key.
    called_cells = (
        frozen.loc[
            frozen["frozen_call_q05"],
            ["well_id", "cell_id"],
        ]
        .drop_duplicates()
        .assign(cell_has_any_frozen_call=True)
    )

    annotated = annotated.merge(
        called_cells,
        on=["well_id", "cell_id"],
        how="left",
        validate="many_to_one",
    )

    annotated["cell_has_any_frozen_call"] = (
        annotated["cell_has_any_frozen_call"]
        .astype("boolean")
        .fillna(False)
        .astype(bool)
    )
    annotated["concordance"] = np.select(
        [annotated["frozen_call_q05"], annotated["cell_has_any_frozen_call"]],
        ["SUPPORTS_CALLED_CONSTRUCT", "DIFFERENT_CONSTRUCT_IN_CALLED_CELL"],
        default="NO_FROZEN_CALL_IN_CELL"
    )
    save_tsv(annotated, outdir / "rescue_existing_call_concordance.tsv")
    summary = annotated.groupby("concordance", dropna=False).agg(
        cell_construct_pairs=("construct", "size"),
        rescue_5_reads=("rescue_5_reads", "sum"),
        rescue_3_reads=("rescue_3_reads", "sum")
    ).reset_index()
    save_tsv(summary, outdir / "rescue_existing_call_concordance_summary.tsv")

    # Left-join onto ALL frozen called pairs, including pairs without any
    # rescue, so the denominator remains the original frozen call universe.
    called = frozen.loc[frozen["frozen_call_q05"]].copy()
    pair = called.merge(rescue_counts, on=keys, how="left", validate="one_to_one")
    for col in ("rescue_5_reads", "rescue_3_reads", "rescue_d1_reads", "rescue_d2_reads"):
        pair[col] = pair[col].fillna(0).astype("int64")
    pair["exact_both"] = pair["signature_5_reads"].gt(0) & pair["signature_3_reads"].gt(0)
    pair["combined_5_reads"] = pair["signature_5_reads"] + pair["rescue_5_reads"]
    pair["combined_3_reads"] = pair["signature_3_reads"] + pair["rescue_3_reads"]
    pair["combined_both"] = pair["combined_5_reads"].gt(0) & pair["combined_3_reads"].gt(0)
    pair["new_pair_completion"] = ~pair["exact_both"] & pair["combined_both"]
    pair["gains_5_end"] = pair["signature_5_reads"].eq(0) & pair["rescue_5_reads"].gt(0)
    pair["gains_3_end"] = pair["signature_3_reads"].eq(0) & pair["rescue_3_reads"].gt(0)
    save_tsv(pair, outdir / "rescue_pair_completion.tsv")
    by_construct = pair.groupby("construct", observed=True).agg(
        frozen_called_pairs=("construct", "size"),
        exact_both=("exact_both", "sum"),
        combined_both=("combined_both", "sum"),
        newly_completed=("new_pair_completion", "sum"),
        gains_5_end=("gains_5_end", "sum"),
        gains_3_end=("gains_3_end", "sum"),
    ).reset_index()
    save_tsv(by_construct, outdir / "rescue_pair_completion_by_construct.tsv")
    log(f"Frozen called pairs: {len(pair):,}; newly completed: {pair['new_pair_completion'].sum():,}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--analysis-root", type=Path,
        default=Path("../results/Teton_Atlas_LO_pilot_B02/analysis")
    )
    parser.add_argument("--rescue", type=Path, default=None)
    parser.add_argument("--frozen-evidence", type=Path, default=None)
    parser.add_argument("--exact-matches", type=Path, default=None)
    parser.add_argument(
        "--guide-manifest",
        type=Path,
        required=True,
        help="Validated DISS guide-design TSV.",
    )
    parser.add_argument("--outdir", type=Path, default=None)
    parser.add_argument("--batch-size", type=int, default=100_000)
    parser.add_argument("--spatial-points-root", type=Path, default=None)
    parser.add_argument("--primer-tube", default="B02")
    parser.add_argument("--expected-wells", default="")
    parser.add_argument("--pilot-regression", action="store_true")
    args = parser.parse_args()
    root = args.analysis_root.resolve()
    rescue_path = args.rescue or root / "stage05l_guide_mismatch_rescue/guide_matches_hamming_0_2.parquet"
    evidence_path = args.frozen_evidence or root / "stage05k_final_guide_calls/cell_guide_evidence.tsv"
    exact_path = args.exact_matches or root / "stage05k_additional_target_discovery/exact_matches.tsv"
    outdir = (args.outdir or root / "stage05l_rescue_validation").resolve()
    if args.batch_size < 1:
        parser.error("--batch-size must be positive")
    outdir.mkdir(parents=True, exist_ok=True)
    log(f"Stage05l validation output: {outdir}")
    guide_lookup = load_spatial_guide_lookup(args.guide_manifest)

    log(
        f"Loaded {len(guide_lookup)} guide targets "
        f"from {args.guide_manifest}"
    )

    matches = load_matches(rescue_path, guide_lookup)
    log(f"Loaded {len(matches):,} unique Stage05l matches")
    frozen = load_frozen_evidence(evidence_path)
    log(f"Loaded {len(frozen):,} frozen Stage05k evidence rows")
    exact_reconciliation(matches, exact_path, outdir)
    parts = spatial_parts(
        root,
        point_root=args.spatial_points_root,
        primer_tube=args.primer_tube,
        expected_wells=args.expected_wells,
        pilot_regression=args.pilot_regression,
    )

    spatial_wells = {well for well, _ in parts}
    match_wells = set(matches["well_id"].dropna().astype(str))
    missing_match_wells = sorted(match_wells - spatial_wells)

    if missing_match_wells:
        raise ValueError(
            f"Missing spatial data for matched wells: "
            f"{missing_match_wells}"
        )

    log(f"Scanning {len(parts)} spatial point partitions")
    joined, point_rows, found_rows = join_spatial(matches, parts, args.batch_size)
    joined.to_parquet(outdir / "rescue_reads_spatially_annotated.parquet", index=False)
    log("Wrote rescue_reads_spatially_annotated.parquet")
    # Candidate-only tables: the distance-0 rows remain available in the
    # complete read-level parquet and in exact-match reconciliation.
    candidate = joined.loc[joined["mismatch_count"].isin([1, 2])].copy()
    save_tsv(count_table(candidate, ["mismatch_count", "rescue_status", "spatial_class"]),
             outdir / "rescue_by_mismatch.tsv")
    save_tsv(count_table(candidate, ["well_id", "mismatch_count", "rescue_status", "spatial_class"]),
             outdir / "rescue_by_well.tsv")
    save_tsv(count_table(candidate, ["guide", "construct", "guide_end", "mismatch_count", "rescue_status", "spatial_class"]),
             outdir / "rescue_by_guide.tsv")
    save_tsv(count_table(candidate, ["rescue_status", "spatial_class"]),
             outdir / "rescue_spatial_classification.tsv")
    summary = pd.DataFrame([
        {"metric": "stage05l_unique_all_distances", "count": len(joined)},
        {"metric": "stage05l_unique_exact", "count": int(joined["mismatch_count"].eq(0).sum())},
        {"metric": "stage05l_unique_distance_1", "count": int(joined["mismatch_count"].eq(1).sum())},
        {"metric": "stage05l_unique_distance_2", "count": int(joined["mismatch_count"].eq(2).sum())},
        {"metric": "candidate_distance_1_2", "count": len(candidate)},
        {"metric": "candidate_unique_spatial_match", "count": int(candidate["spatial_match_count"].eq(1).sum())},
        {"metric": "candidate_no_spatial_match", "count": int(candidate["spatial_match_count"].eq(0).sum())},
        {"metric": "candidate_duplicate_spatial_match", "count": int(candidate["spatial_match_count"].gt(1).sum())},
        {"metric": "candidate_primary_rescue", "count": int(candidate["primary_rescue"].sum())},
        {"metric": "candidate_cellular_rescue", "count": int(candidate["cellular_rescue"].sum())},
        {"metric": "candidate_extracellular_primary", "count": int((candidate["primary_rescue"] & candidate["spatial_class"].eq("EXTRACELLULAR")).sum())},
        {"metric": "b02_total_spatial_points", "count": sum(point_rows.values())},
    ])
    save_tsv(summary, outdir / "rescue_validation_summary.tsv")
    well_points = pd.DataFrame([
        {"well_id": well, "b02_spatial_points": total,
         "matched_spatial_rows_all_distances": found_rows[well]}
        for well, total in sorted(point_rows.items())
    ])
    save_tsv(well_points, outdir / "b02_spatial_scan_summary.tsv")
    construct_concordance(joined, frozen, outdir)
    log("Stage05l validation complete; no frozen Stage05k files modified")


if __name__ == "__main__":
    main()
