#!/usr/bin/env python3

"""Classify DISS cells by their primary guide gene families.

This stage performs guide-family classification only.

It does not infer editing, assign individual cut sites to guides,
or perform statistical modelling.
"""

import argparse
import hashlib
import json
import re
from pathlib import Path

import pandas as pd

from diss_guide_manifest import load_construct_manifest


KEY = ["well", "cell_id"]


def parse_args():
    parser = argparse.ArgumentParser()

    parser.add_argument("--cells", type=Path, required=True)
    parser.add_argument("--assignments", type=Path, required=True)
    parser.add_argument("--guide-manifest", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)

    return parser.parse_args()


def require(condition, message):
    if not bool(condition):
        raise RuntimeError(message)


def sha256(path):
    digest = hashlib.sha256()

    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)

    return digest.hexdigest()


def classify_family(n_p3, annotation_state, families):
    """Classify primary P3 guide calls by distinct target genes."""

    if n_p3 == 0:
        if annotation_state in {
            "GUIDE_EVIDENCE_UNCALLED",
            "NO_GUIDE_EVIDENCE",
        }:
            return annotation_state

        return "INVALID"

    if not families or len(families) > n_p3:
        return "INVALID"

    if n_p3 == 1:
        if len(families) != 1:
            return "INVALID"

        return f"SINGLE_{families[0]}"

    if n_p3 > 1:
        if len(families) == 1:
            return f"MULTIPLE_{families[0]}_ONLY"

        return "MULTIPLE_MIXED"

    return "INVALID"


def main():
    args = parse_args()

    paths = {
        "cells": args.cells.resolve(),
        "assignments": args.assignments.resolve(),
        "guide_manifest": args.guide_manifest.resolve(),
    }

    for name, path in paths.items():
        require(path.is_file(), f"Missing {name}: {path}")

    input_hashes = {
        name: sha256(path)
        for name, path in paths.items()
    }

    cells = pd.read_parquet(paths["cells"])
    assignments = pd.read_parquet(paths["assignments"])

    require(
        not cells.duplicated(KEY).any(),
        "Duplicate DISS cell keys",
    )

    require(
        not assignments.duplicated(KEY + ["guide"]).any(),
        "Duplicate guide assignment keys",
    )

    require(
        {"guide_annotation_state", "primary_n_called"}.issubset(cells.columns),
        "Missing guide annotation columns",
    )

    require(
        {"guide", "stage05l_p3_called"}.issubset(assignments.columns),
        "Missing guide assignment columns",
    )

    # Only primary P3 calls contribute to guide-family classification.
    primary = assignments.loc[
        assignments["stage05l_p3_called"].astype(bool),
        KEY + ["guide"],
    ].copy()

    constructs = load_construct_manifest(paths["guide_manifest"])
    genes = sorted(set(constructs.values()))

    require(
        assignments["guide"].notna().all(),
        "Null guide assignment",
    )

    unknown = sorted(
        set(assignments["guide"].astype(str)) - set(constructs)
    )

    require(
        not unknown,
        f"Unknown guide constructs: {unknown}",
    )

    primary["guide_gene"] = primary["guide"].map(constructs)

    require(
        primary["guide_gene"].notna().all(),
        "Missing primary guide gene annotation",
    )

    # Exclude guide-positive cells without DISS observations.
    primary = primary.merge(
        cells[KEY],
        on=KEY,
        how="inner",
        validate="many_to_one",
    )

    # Generate one count column per manifest-defined gene family.
    gene_slugs = {
        gene: re.sub(r"[^a-z0-9]+", "_", gene.lower()).strip("_")
        for gene in genes
    }

    require(
        all(gene_slugs.values()),
        "Gene name cannot produce an empty count column",
    )

    family_columns = {
        gene: f"n_{slug}"
        for gene, slug in gene_slugs.items()
    }

    require(
        len(set(family_columns.values())) == len(genes),
        "Gene-family count column collision",
    )

    aggregations = {
        "n_p3": ("guide", "size"),
        **{
            family_columns[gene]: (
                "guide_gene",
                lambda values, gene=gene: int(values.eq(gene).sum()),
            )
            for gene in genes
        },
        "guide_list": (
            "guide",
            lambda values: ";".join(sorted(values.astype(str))),
        ),
    }

    counts = (
        primary.groupby(KEY, observed=True)
        .agg(**aggregations)
        .reset_index()
    )

    result = cells.merge(
        counts,
        on=KEY,
        how="left",
        validate="one_to_one",
    )

    for column in ["n_p3", *family_columns.values()]:
        result[column] = result[column].fillna(0).astype(int)

    require(
        result[list(family_columns.values())].sum(axis=1).eq(
            result["n_p3"]
        ).all(),
        "Gene-family counts do not sum to primary P3 multiplicity",
    )

    result["guide_list"] = result["guide_list"].fillna("")

    require(
        result["n_p3"].eq(
            result["primary_n_called"].fillna(0).astype(int)
        ).all(),
        "Primary guide multiplicity mismatch",
    )

    gene_sets = (
        primary.groupby(KEY, observed=True)["guide_gene"]
        .agg(lambda values: tuple(sorted(set(values))))
        .to_dict()
    )

    result["guide_family_class"] = [
        classify_family(
            int(n_p3),
            annotation_state,
            gene_sets.get((well, cell_id), ()),
        )
        for well, cell_id, n_p3, annotation_state in result[
            KEY + ["n_p3", "guide_annotation_state"]
        ].itertuples(index=False, name=None)
    ]

    require(
        not result.guide_family_class.eq("INVALID").any(),
        "Unclassified DISS cells",
    )

    require(
        len(result) == len(cells),
        "DISS cell count changed",
    )

    require(
        result[KEY].equals(cells[KEY]),
        "DISS cell ordering changed",
    )

    outdir = args.outdir.resolve()
    outdir.mkdir(parents=True, exist_ok=True)

    output = outdir / "diss_cells_guide_family_classes.parquet"

    result.to_parquet(output, index=False)

    for name, path in paths.items():
        require(
            sha256(path) == input_hashes[name],
            f"Input changed: {name}",
        )

    manifest = {
        "stage": "diss_guide_family_classification",
        "inputs": {
            name: {
                "path": str(path),
                "sha256": input_hashes[name],
            }
            for name, path in paths.items()
        },
        "outputs": {
            output.name: {
                "rows": len(result),
                "sha256": sha256(output),
            }
        },
        "guide_families": genes,
        "primary_policy": "P3_SPECIFIC",
        "classification_counts": {
            str(key): int(value)
            for key, value in result.guide_family_class.value_counts().items()
        },
        "editing_status": "NOT_ASSESSED",
    }

    manifest_path = outdir / "guide_family_classification_manifest.json"

    manifest_path.write_text(
        json.dumps(manifest, indent=2) + "\n"
    )

    print(result.guide_family_class.value_counts().to_string())
    print(f"\nPASS: {len(result):,} DISS cells classified")
    print(f"Output: {output}")


if __name__ == "__main__":
    main()
