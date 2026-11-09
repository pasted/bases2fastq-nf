#!/usr/bin/env python3

"""Read and validate DISS guide-design manifests."""

import csv
import re
from collections import defaultdict
from pathlib import Path


REQUIRED_COLUMNS = (
    "target_id",
    "construct_id",
    "gene",
    "arm",
    "sequence_5to3",
)

GUIDE_LENGTH = 19


def load_guide_manifest(path):
    """Return ordered target_id -> 19-nt sequence mappings."""

    path = Path(path)

    if not path.is_file():
        raise FileNotFoundError(path)

    targets = {}
    construct_arms = defaultdict(set)
    construct_genes = {}

    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        if reader.fieldnames is None:
            raise ValueError("Guide manifest is empty")

        if tuple(reader.fieldnames) != REQUIRED_COLUMNS:
            raise ValueError(
                "Unexpected guide manifest columns: "
                f"{reader.fieldnames}"
            )

        for line_number, row in enumerate(reader, start=2):
            if None in row:
                raise ValueError(
                    f"Line {line_number}: too many fields"
                )

            if any(value is None for value in row.values()):
                raise ValueError(
                    f"Line {line_number}: missing field"
                )

            row = {
                key: value.strip()
                for key, value in row.items()
            }

            target_id = row["target_id"]
            construct_id = row["construct_id"]
            gene = row["gene"]
            arm = row["arm"]
            sequence = row["sequence_5to3"]

            if not construct_id or not gene:
                raise ValueError(
                    f"Line {line_number}: empty construct or gene"
                )

            if arm not in {"3", "5"}:
                raise ValueError(
                    f"Line {line_number}: invalid arm {arm!r}"
                )

            if target_id != f"{construct_id}_{arm}":
                raise ValueError(
                    f"Line {line_number}: inconsistent target ID"
                )

            if not re.fullmatch(
                rf"[ACGT]{{{GUIDE_LENGTH}}}",
                sequence,
            ):
                raise ValueError(
                    f"Line {line_number}: invalid guide sequence"
                )

            if target_id in targets:
                raise ValueError(
                    f"Duplicate target ID: {target_id}"
                )

            if (
                construct_id in construct_genes
                and construct_genes[construct_id] != gene
            ):
                raise ValueError(
                    f"Construct {construct_id} has "
                    "inconsistent gene assignments"
                )

            targets[target_id] = sequence
            construct_arms[construct_id].add(arm)
            construct_genes[construct_id] = gene

    if not targets:
        raise ValueError("Guide manifest contains no targets")

    for construct_id, arms in construct_arms.items():
        if arms != {"3", "5"}:
            raise ValueError(
                f"Construct {construct_id} requires "
                f"5' and 3' arms; found {sorted(arms)}"
            )

    return targets


def load_construct_manifest(path):
    """Return ordered construct_id -> explicit manifest gene mappings."""

    # Validate the complete guide design before extracting metadata.
    load_guide_manifest(path)

    constructs = {}

    with Path(path).open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")

        for row in reader:
            construct_id = row["construct_id"].strip()
            gene = row["gene"].strip()

            existing = constructs.get(construct_id)

            if existing is not None and existing != gene:
                raise ValueError(
                    f"Construct {construct_id} has "
                    "inconsistent gene assignments"
                )

            constructs.setdefault(construct_id, gene)

    return constructs
