#!/usr/bin/env python3
"""Deterministic non-B02 DISS fixture; synthetic biological evidence only."""
import argparse
import gzip
import random
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import binomtest

WELLS = ("X1", "X2", "Y1")
CONSTRUCT_GENES = (
    ("MTOR_A", "MTOR"),
    ("MAPT_B", "MAPT"),
    ("APP_C", "APP"),
)
POLICIES = ("P0_EXACT", "P1_EXACT_D1", "P2_EXACT_D1_D2", "P3_SPECIFIC")
KEY = ["well_id", "cell_id", "guide"]


def write_tsv(frame, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False)


def bh_adjust(values):
    """Independent Benjamini-Hochberg correction for a vector with NaNs."""
    result = np.full(len(values), np.nan)
    positions = np.flatnonzero(np.isfinite(values))
    if not len(positions):
        return result
    order = positions[np.argsort(np.asarray(values)[positions])]
    ranked = np.asarray(values)[order] * len(order) / np.arange(1, len(order) + 1)
    result[order] = np.minimum(1.0, np.minimum.accumulate(ranked[::-1])[::-1])
    return result


def mutate(sequence, mismatch_count):
    result = list(sequence)
    for pos in (3, 11)[:mismatch_count]:
        result[pos] = next(base for base in "ACGT" if base != result[pos])
    return "".join(result)


def make_matrix(records, constructs):
    """Independent per-well exact binomial-test oracle, not pipeline make_matrix."""
    if not records:
        raise ValueError("Empty guide read set")
    reads = pd.DataFrame(records)
    cells = reads.loc[reads.cell_id.gt(0), ["well_id", "cell_id"]].drop_duplicates()
    rows = []
    for well in WELLS:
        extra = reads.loc[reads.well_id.eq(well) & reads.cell_id.eq(0)]
        for cell_id in cells.loc[cells.well_id.eq(well), "cell_id"]:
            cell = reads.loc[reads.well_id.eq(well) & reads.cell_id.eq(cell_id)]
            for construct in constructs:
                observed = cell.loc[cell.guide.eq(construct)]
                background = extra.loc[extra.guide.eq(construct)]
                k, n = len(observed), len(cell)
                p_bg = len(background) / len(extra) if len(extra) else np.nan
                p = binomtest(k, n, p_bg, alternative="greater").pvalue if k and p_bg > 0 else (
                    np.nan if k and (p_bg == 0 or np.isnan(p_bg)) else 1.0
                )
                n5 = int(observed.arm.eq("5").sum())
                n3 = int(observed.arm.eq("3").sum())
                rows.append({
                    "well_id": well, "cell_id": int(cell_id), "guide": construct,
                    "guide_reads": k, "nuclear_reads": int(observed.is_nuclear.sum()),
                    "signature_5_reads": n5, "signature_3_reads": n3,
                    "total_cell_guide_reads": n,
                    "background_reads": len(background),
                    "background_total_reads": len(extra),
                    "background_fraction": p_bg, "observed": bool(k),
                    "observed_fraction": k / n,
                    "expected_background_reads": n * p_bg,
                    "fold_enrichment": (k / n) / p_bg if p_bg > 0 else np.nan,
                    "both_signatures": bool(n5 and n3), "binomial_p": p,
                })
    matrix = pd.DataFrame(rows)
    matrix["binomial_q"] = np.nan
    for _, idx in matrix.groupby("well_id", sort=False).groups.items():
        matrix.loc[idx, "binomial_q"] = bh_adjust(matrix.loc[idx, "binomial_p"].to_numpy())
    matrix["guide_called"] = matrix.binomial_q.lt(0.05).fillna(False)
    assert not matrix.duplicated(KEY).any()
    assert int(matrix.guide_reads.sum()) == int(reads.cell_id.gt(0).sum())
    return matrix


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--outdir", type=Path, default=Path("results/stage18d5_non_b02_fixture"))
    args = parser.parse_args()
    root = args.outdir.resolve()
    if root.exists() and any(root.iterdir()):
        parser.error(f"Refusing to overwrite existing fixture: {root}")
    analysis = root / "analysis"
    # Generate an entirely synthetic six-arm manifest. These sequences are
    # unrelated to the named human genes and have no biological target claim.
    rng = random.Random(1805)
    complement = str.maketrans("ACGT", "TGCA")
    manifest_rows = []
    accepted = []
    for construct, gene in CONSTRUCT_GENES:
        for arm in ("5", "3"):
            for _ in range(10000):
                candidate = "".join(rng.choice("ACGT") for _ in range(19))
                good = all(
                    min(
                        sum(a != b for a, b in zip(candidate, other)),
                        sum(a != b for a, b in zip(candidate, other.translate(complement)[::-1])),
                    ) >= 8
                    for other in accepted
                )
                if good:
                    accepted.append(candidate)
                    break
            else:
                raise RuntimeError("Could not generate separated guide sequences")
            manifest_rows.append({
                "target_id": f"{construct}_{arm}",
                "construct_id": construct,
                "gene": gene,
                "arm": arm,
                "sequence_5to3": candidate,
            })
    assert len(manifest_rows) == 6
    manifest = pd.DataFrame(manifest_rows)
    write_tsv(manifest, root / "alternative_guides.tsv")
    sequences = dict(zip(manifest.target_id, manifest.sequence_5to3))
    constructs = list(dict.fromkeys(manifest.construct_id))
    assert set(constructs) == {"MTOR_A", "MAPT_B", "APP_C"}

    records = []
    ids = Counter()
    def add(well, cell_id, construct, arm, n, distance=0, spatial=True, annotation=None):
        for _ in range(n):
            ids[well] += 1
            target = f"{construct}_{arm}"
            records.append({
                "well_id": well, "read_id": f"{well}_r{ids[well]:06d}",
                "cell_id": cell_id, "guide": construct, "arm": arm,
                "target_id": target, "mismatch_count": distance,
                "sequence": mutate(sequences[target], distance),
                "is_nuclear": bool(cell_id > 0 and ids[well] % 4 == 0),
                "spatial": spatial,
                "target_name": annotation or (target if distance == 0 else "Unaligned"),
            })

    # Background is measured independently in each well and construct.
    for well in WELLS:
        for construct in constructs:
            for arm in ("5", "3"):
                add(well, 0, construct, arm, 4)

    # Exact-only, guide-only, multi-guide, and weakly supported cells.
    for well, cell, major in (
        ("X1", 1, "MTOR_A"), ("X1", 2, "MAPT_B"),
        ("X1", 3, "MTOR_A"), ("X2", 1, "APP_C"),
    ):
        for arm in ("5", "3"):
            add(well, cell, major, arm, 12)
        for other in constructs:
            if other != major:
                add(well, cell, other, "5", 1)

    # X2:2 has weak exact evidence but strong d1/d2 rescued support.
    for construct in constructs:
        add("X2", 2, construct, "5", 1)
    add("X2", 2, "MTOR_A", "3", 1)
    for arm in ("5", "3"):
        add("X2", 2, "MTOR_A", arm, 14, distance=1)
        add("X2", 2, "MTOR_A", arm, 2, distance=2)

    # Two strongly represented guides in one cell and one uncalled cell.
    for construct in ("MTOR_A", "MAPT_B"):
        for arm in ("5", "3"):
            add("Y1", 1, construct, arm, 15)
    add("Y1", 1, "APP_C", "5", 1)
    for construct in constructs:
        add("Y1", 2, construct, "5", 1)

    # These should be found by the scanner but excluded by spatial eligibility.
    add("Y1", 2, "MTOR_A", "3", 1, distance=1, spatial=False)
    add("X1", 2, "APP_C", "3", 1, distance=1, annotation="OtherTarget")

    # Independently verify that the scanner will recover the intended unique
    # guide and exact Hamming distance for every synthetic 19-nt sequence.
    complement = str.maketrans("ACGT", "TGCA")
    for record in records:
        distances = {
            target: min(
                sum(a != b for a, b in zip(record["sequence"], candidate))
                for candidate in (sequence, sequence.translate(complement)[::-1])
            )
            for target, sequence in sequences.items()
        }
        best_distance = min(distances.values())
        best_targets = [
            target for target, distance in distances.items()
            if distance == best_distance
        ]
        assert best_distance == record["mismatch_count"], record["read_id"]
        assert best_targets == [record["target_id"]], record["read_id"]

    # Nonmatching FASTQ records are omitted from guide analyses.
    fastq_rows = []
    for well in WELLS:
        fastq = root / "fastqs" / f"Well{well}" / f"synthetic_{well}_C03_R1.fastq.gz"
        fastq.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(fastq, "wt") as out:
            for record in (r for r in records if r["well_id"] == well):
                seq = record["sequence"]
                out.write(f"@{record['read_id']}\n{seq}\n+\n{'I' * len(seq)}\n")
            out.write(f"@{well}_unmatched\n{'N' * 19}\n+\n{'I' * 19}\n")
        fastq_rows.append({"well": well, "fastq": str(fastq)})
    write_tsv(pd.DataFrame(fastq_rows), root / "run_manifest.tsv")

    point_rows, exact_rows = [], []
    for record in records:
        well = record["well_id"]
        base = {
            "read_id": record["read_id"], "well_id": well,
            "target_name": record["target_name"], "target_index": 0,
            "label_Cell_global": record["cell_id"], "label_Nuclear": 0,
            "is_nuclear": record["is_nuclear"], "tile_id": "tile1",
            "Xum": float(10 + record["cell_id"]), "Yum": 20.0,
            "Zum": 0.0,
        }
        exact_rows.append(base)
        if record["spatial"]:
            point_rows.append(base)
    exact_dir = analysis / "stage05k_cell_target_matrix"
    exact_dir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(exact_rows).to_parquet(exact_dir / "C03_annotated_reads_with_cell_assignment.parquet", index=False)
    point_root = analysis / "synthetic_C03.zarr" / "points"
    for well in WELLS:
        directory = point_root / f"{well}-points-C03" / "points.parquet"
        directory.mkdir(parents=True, exist_ok=True)
        pd.DataFrame(r for r in point_rows if r["well_id"] == well).to_parquet(
            directory / "part.0.parquet", index=False
        )
    exact_matches = pd.DataFrame([
        {"well_id": record["well_id"], "read_id": record["read_id"], "guide": record["target_id"]}
        for record in records if record["mismatch_count"] == 0
    ])
    write_tsv(exact_matches, analysis / "stage05k_additional_target_discovery" / "exact_matches.tsv")

    def policy_records(name):
        return [
            r for r in records if r["mismatch_count"] == 0 or (
                r["mismatch_count"] <= {"P1_EXACT_D1": 1, "P2_EXACT_D1_D2": 2, "P3_SPECIFIC": 2}.get(name, 0)
                and r["mismatch_count"] > 0 and r["spatial"] and r["target_name"] == "Unaligned"
            )
        ]
    matrices = {policy: make_matrix(policy_records(policy), constructs) for policy in POLICIES}
    p0, p3 = matrices["P0_EXACT"], matrices["P3_SPECIFIC"]
    frozen = p0.copy()
    frozen["call_q05"] = frozen["guide_called"]
    write_tsv(frozen, analysis / "stage05k_final_guide_calls" / "cell_guide_evidence.tsv")

    identity = matrices["P0_EXACT"][KEY].copy()
    for policy, matrix in matrices.items():
        identity = identity.merge(matrix[KEY + ["guide_called"]].rename(columns={"guide_called": policy}), on=KEY, validate="one_to_one")
    identity["pattern"] = identity[list(POLICIES)].astype(int).astype(str).agg("".join, axis=1)
    write_tsv(identity, analysis / "stage05l_call_stability_and_calibration" / "call_identity_by_policy.tsv")
    fixed = identity[["well_id", "cell_id"]].drop_duplicates().copy()
    for policy in POLICIES:
        calls = identity.groupby(["well_id", "cell_id"])[policy].sum().rename(f"{policy}_n_called")
        fixed = fixed.join(calls, on=["well_id", "cell_id"])
        fixed[f"{policy}_status"] = np.select([fixed[f"{policy}_n_called"].eq(0), fixed[f"{policy}_n_called"].eq(1)], ["UNCALLED", "SINGLE"], default="MULTIPLE")
    write_tsv(fixed, analysis / "stage05l_call_stability_and_calibration" / "fixed_universe_cell_status.tsv")

    qc = p3.copy()
    qc.insert(0, "policy", "P3_SPECIFIC")
    exact_counts = Counter((r["well_id"], r["cell_id"], r["guide"], r["arm"]) for r in records if r["mismatch_count"] == 0 and r["cell_id"] > 0)
    rescue_counts = Counter((r["well_id"], r["cell_id"], r["guide"], r["arm"], r["mismatch_count"]) for r in policy_records("P3_SPECIFIC") if r["mismatch_count"] > 0 and r["cell_id"] > 0)
    p0_lookup = p0.set_index(KEY)
    for idx, row in qc.iterrows():
        well, cell, guide = row[KEY]
        e5, e3 = (exact_counts[(well, cell, guide, arm)] for arm in ("5", "3"))
        d15, d13, d25, d23 = (rescue_counts[(well, cell, guide, arm, distance)] for distance, arm in ((1, "5"), (1, "3"), (2, "5"), (2, "3")))
        for column, value in {
            "exact_5_reads": e5, "exact_3_reads": e3, "exact_reads": e5 + e3,
            "d1_5_reads": d15, "d1_3_reads": d13, "d2_5_reads": d25, "d2_3_reads": d23,
            "d1_reads": d15 + d13, "d2_reads": d25 + d23,
            "rescue_reads": d15 + d13 + d25 + d23,
            "exact_both_ends": bool(e5 and e3),
            "combined_both_ends": bool(e5 + d15 + d25 and e3 + d13 + d23),
        }.items():
            qc.at[idx, column] = value
        qc.at[idx, "frozen_q"] = p0_lookup.loc[(well, cell, guide), "binomial_q"]
        qc.at[idx, "frozen_called"] = bool(p0_lookup.loc[(well, cell, guide), "guide_called"])
    read_count_columns = [
        "exact_5_reads", "exact_3_reads", "exact_reads",
        "d1_5_reads", "d1_3_reads", "d2_5_reads", "d2_3_reads",
        "d1_reads", "d2_reads", "rescue_reads",
    ]
    qc[read_count_columns] = qc[read_count_columns].astype("int64")
    qc["frozen_called"] = qc["frozen_called"].astype(bool)
    qc["newly_completed_both_ends"] = qc.combined_both_ends & ~qc.exact_both_ends
    qc["rescue_fraction"] = qc.rescue_reads / qc.guide_reads.replace(0, np.nan)
    qc["d2_fraction"] = qc.d2_reads / qc.guide_reads.replace(0, np.nan)
    qc[["rescue_fraction", "d2_fraction"]] = qc[["rescue_fraction", "d2_fraction"]].fillna(0.0)
    qc["cell_top_reads"] = qc.groupby(["well_id", "cell_id"]).guide_reads.transform("max")
    qc["cell_n_top_guides"] = qc.guide_reads.eq(qc.cell_top_reads).groupby([qc.well_id, qc.cell_id]).transform("sum")
    qc["is_unique_top"] = qc.guide_reads.eq(qc.cell_top_reads) & qc.cell_n_top_guides.eq(1)
    qc["guide_fraction_in_cell"] = qc.guide_reads / qc.total_cell_guide_reads
    qc["cell_n_called"] = qc.groupby(["well_id", "cell_id"]).guide_called.transform("sum")
    qc["cell_multiple_called"] = qc.cell_n_called.gt(1)
    qc["qc_category"] = np.where(qc.both_signatures & qc.is_unique_top & qc.guide_called, "STRONG_DUAL_END_SINGLE_DOMINANT", "OTHER")
    qc["call_change"] = np.select([qc.guide_called & ~qc.frozen_called, ~qc.guide_called & qc.frozen_called, qc.guide_called & qc.frozen_called], ["NEW", "LOST", "RETAINED"], default="NOT_CALLED")
    qc["reconstructed_reads"] = qc.guide_reads
    qc["exact_both_ends"] = qc["exact_both_ends"].astype(bool)
    qc["combined_both_ends"] = qc["combined_both_ends"].astype(bool)
    qc_path = analysis / "stage05l_call_quality_assessment" / "called_and_lost_call_evidence.parquet"
    qc_path.parent.mkdir(parents=True, exist_ok=True)
    qc.to_parquet(qc_path, index=False)
    assert (qc.exact_reads + qc.rescue_reads == qc.guide_reads).all()

    # Compact but internally complete Stage05i DISS metadata universe.
    cell_keys = [("X1", 1), ("X1", 2), ("X2", 1), ("X2", 2), ("Y1", 1), ("Y1", 2), ("Y1", 3)]
    target_names = ["IFITM3_rs34481144", "PLCG2_cutsite_A"]
    genes = ["IFITM3", "PLCG2"]
    feature_rows = []
    for name, gene in zip(target_names, genes):
        feature_rows.append({"feature_id": name, "target_name": name, "assay_class": "SNV" if gene == "IFITM3" else "CUTSITE", "gene": gene, "accession": "synthetic", "allele_design": "NA", "expected_genotype": "NA", "expected_diss_snv_position_1based": 1, "snv_reference_base": "A", "production_reference_source": "SYNTHETIC", "empirical_reference_override": "NONE", "production_reference_30nt": "A" * 30, "observed_DISS_genotype": "NA", "observed_DISS_haplotype_state": "NA", "genotype_qc_status": "NOT_ASSESSED"})
    features = pd.DataFrame(feature_rows)
    cells, transcripts, target_counts, allele_counts = [], [], [], []
    for well, cell in cell_keys:
        uid = f"{well}:{cell}"
        metadata = {"well_cell_id": uid, "well": well, "cell_id": cell, "x": float(cell * 10), "y": 25.0, "total_diss_reads": 2, "unique_targets": 2, "nuclear_diss_reads": 1, "transduced": "UNKNOWN", "fixation": "SYNTHETIC", "post_fix_treatment": "NONE", "analysis_group": "SYNTHETIC_C03", "notes": "synthetic-only"}
        cells.append(metadata)
        for i, (target, gene) in enumerate(zip(target_names, genes)):
            transcripts.append({"transcript_id": f"{uid}:{i}", "well": well, "tile": "tile1", "x": metadata["x"], "y": metadata["y"], "coordinate_units": "micrometre", "cell_id": cell, "is_nuclear": bool(i == 0), "target_name": target, "feature_id": target, "gene": gene, "assay_class": features.iloc[i].assay_class, "confidence_tier": "SYNTHETIC", "identity_mismatches": 0, "snv_biological_base": None, "snv_intended_allele": None, "haplotype_id": None, "haplotype_normalisation_applied": False, "haplotype_snv_concordant": False, "transduced": metadata["transduced"], "fixation": metadata["fixation"], "post_fix_treatment": metadata["post_fix_treatment"], "analysis_group": metadata["analysis_group"], "notes": metadata["notes"], "treatment": "NONE", "cell_associated": True, "well_cell_id": uid})
            target_counts.append({"well_cell_id": uid, "well": well, "cell_id": cell, "target_name": target, "gene": gene, "assay_class": features.iloc[i].assay_class, "read_count": 1, "nuclear_read_count": int(i == 0)})
            allele_counts.append({"well_cell_id": uid, "well": well, "cell_id": cell, "target_name": target, "biological_allele": "A", "allele_feature": f"{target}:A", "read_count": 1})
    for well in WELLS:
        transcripts.append({"transcript_id": f"{well}:unassociated", "well": well, "tile": "tile1", "x": 0.0, "y": 0.0, "coordinate_units": "micrometre", "cell_id": 0, "is_nuclear": False, "target_name": target_names[0], "feature_id": target_names[0], "gene": genes[0], "assay_class": "SNV", "confidence_tier": "SYNTHETIC", "identity_mismatches": 0, "snv_biological_base": None, "snv_intended_allele": None, "haplotype_id": None, "haplotype_normalisation_applied": False, "haplotype_snv_concordant": False, "transduced": None, "fixation": None, "post_fix_treatment": None, "analysis_group": None, "notes": None, "treatment": None, "cell_associated": False, "well_cell_id": None})
    interop = analysis / "stage05i_interoperability_exports"
    interop.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(transcripts).to_parquet(interop / "DISS_transcripts_final.parquet", index=False)
    write_tsv(pd.DataFrame(cells), interop / "DISS_cell_metadata.tsv.gz")
    write_tsv(features, interop / "DISS_feature_metadata.tsv")
    write_tsv(pd.DataFrame(target_counts), interop / "DISS_cell_target_counts.tsv.gz")
    write_tsv(pd.DataFrame(allele_counts), interop / "DISS_cell_allele_counts.tsv.gz")

    predicted = {name: [list(row) for row in mat.loc[mat.guide_called, KEY].itertuples(index=False, name=None)] for name, mat in matrices.items()}
    summary = {"wells": list(WELLS), "constructs": constructs, "primer_tube": "C03", "records": len(records), "DISS_cells": len(cells), "DISS_transcripts": len(transcripts), "P0_calls": predicted["P0_EXACT"], "P3_calls": predicted["P3_SPECIFIC"], "policy_calls": {name: len(rows) for name, rows in predicted.items()}}
    (root / "expected_truth.json").write_text(json.dumps(summary, indent=2) + "\n")
    assert len(records) == len(set((r["well_id"], r["read_id"]) for r in records))
    assert ("X2", 2, "MTOR_A") not in map(tuple, predicted["P0_EXACT"])
    assert ("X2", 2, "MTOR_A") in map(tuple, predicted["P3_SPECIFIC"])
    assert len(predicted["P0_EXACT"]) == 6
    assert len(predicted["P3_SPECIFIC"]) == 7
    assert ("Y1", 1, "MTOR_A") in map(tuple, predicted["P3_SPECIFIC"])
    assert ("Y1", 1, "MAPT_B") in map(tuple, predicted["P3_SPECIFIC"])
    assert len(p0) == len(p3) == len(identity) == len(qc) == 21
    print(json.dumps(summary, indent=2))
    print(f"STAGE18D.5a FIXTURE GENERATED: {root}")


if __name__ == "__main__":
    main()
