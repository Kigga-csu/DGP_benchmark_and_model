#!/usr/bin/env python3
"""Create benchmark splits for disease-gene association edge tables."""

from __future__ import annotations

import argparse
import csv
import random
from dataclasses import dataclass
from pathlib import Path


@dataclass(frozen=True, order=True)
class Edge:
    disease_id: str
    gene_id: str
    first_seen_year: int | None = None


@dataclass(frozen=True)
class Split:
    train: list[Edge]
    valid: list[Edge]
    test: list[Edge]


def make_random_edge_split(
    edges: list[Edge],
    *,
    seed: int,
    train_frac: float = 0.8,
    valid_frac: float = 0.1,
) -> Split:
    _validate_fractions(train_frac, valid_frac)
    shuffled = list(edges)
    random.Random(seed).shuffle(shuffled)

    train_end = int(len(shuffled) * train_frac)
    valid_end = train_end + int(len(shuffled) * valid_frac)
    return Split(
        train=shuffled[:train_end],
        valid=shuffled[train_end:valid_end],
        test=shuffled[valid_end:],
    )


def make_cold_disease_split(
    edges: list[Edge],
    *,
    seed: int,
    test_frac: float = 0.2,
    valid_frac: float = 0.1,
) -> Split:
    diseases = sorted({edge.disease_id for edge in edges})
    train_ids, valid_ids, test_ids = _split_ids(
        diseases, seed=seed, test_frac=test_frac, valid_frac=valid_frac
    )
    return _partition_by_ids(edges, "disease_id", train_ids, valid_ids, test_ids)


def make_cold_gene_split(
    edges: list[Edge],
    *,
    seed: int,
    test_frac: float = 0.2,
    valid_frac: float = 0.1,
) -> Split:
    genes = sorted({edge.gene_id for edge in edges})
    train_ids, valid_ids, test_ids = _split_ids(
        genes, seed=seed, test_frac=test_frac, valid_frac=valid_frac
    )
    return _partition_by_ids(edges, "gene_id", train_ids, valid_ids, test_ids)


def make_temporal_split(
    edges: list[Edge],
    *,
    cutoff_year: int,
    valid_year: int | None = None,
) -> Split:
    if any(edge.first_seen_year is None for edge in edges):
        raise ValueError("Temporal split requires first_seen_year for every edge")

    if valid_year is None:
        valid_year = cutoff_year

    train = [edge for edge in edges if edge.first_seen_year <= valid_year]
    valid = [
        edge
        for edge in edges
        if valid_year < edge.first_seen_year <= cutoff_year
    ]
    test = [edge for edge in edges if edge.first_seen_year > cutoff_year]
    return Split(train=train, valid=valid, test=test)


def read_edges(path: Path) -> list[Edge]:
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = {"disease_id", "gene_id"}
        missing = required - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")

        edges = []
        for row in reader:
            year_raw = (row.get("first_seen_year") or "").strip()
            year = int(year_raw) if year_raw else None
            edges.append(Edge(row["disease_id"], row["gene_id"], year))
        return edges


def write_split(split: Split, output_dir: Path) -> None:
    output_dir.mkdir(parents=True, exist_ok=True)
    for name, edges in (("train", split.train), ("valid", split.valid), ("test", split.test)):
        _write_edges(output_dir / f"{name}.tsv", edges)


def _write_edges(path: Path, edges: list[Edge]) -> None:
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(
            handle,
            fieldnames=["disease_id", "gene_id", "first_seen_year"],
            delimiter="\t",
        )
        writer.writeheader()
        for edge in sorted(edges):
            writer.writerow(
                {
                    "disease_id": edge.disease_id,
                    "gene_id": edge.gene_id,
                    "first_seen_year": "" if edge.first_seen_year is None else edge.first_seen_year,
                }
            )


def _split_ids(
    ids: list[str],
    *,
    seed: int,
    test_frac: float,
    valid_frac: float,
) -> tuple[set[str], set[str], set[str]]:
    _validate_fractions(1.0 - test_frac - valid_frac, valid_frac)
    shuffled = list(ids)
    random.Random(seed).shuffle(shuffled)

    test_n = max(1, int(round(len(shuffled) * test_frac))) if shuffled else 0
    valid_n = max(1, int(round(len(shuffled) * valid_frac))) if len(shuffled) - test_n > 1 else 0

    test_ids = set(shuffled[:test_n])
    valid_ids = set(shuffled[test_n : test_n + valid_n])
    train_ids = set(shuffled[test_n + valid_n :])
    return train_ids, valid_ids, test_ids


def _partition_by_ids(
    edges: list[Edge],
    attr: str,
    train_ids: set[str],
    valid_ids: set[str],
    test_ids: set[str],
) -> Split:
    train: list[Edge] = []
    valid: list[Edge] = []
    test: list[Edge] = []
    for edge in edges:
        value = getattr(edge, attr)
        if value in test_ids:
            test.append(edge)
        elif value in valid_ids:
            valid.append(edge)
        elif value in train_ids:
            train.append(edge)
    return Split(train=train, valid=valid, test=test)


def _validate_fractions(first: float, second: float) -> None:
    if first < 0 or second < 0 or first + second > 1:
        raise ValueError("Split fractions must be non-negative and sum to at most 1")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--edges", type=Path, required=True, help="Input GDA edge TSV")
    parser.add_argument("--out", type=Path, required=True, help="Output split directory")
    parser.add_argument(
        "--mode",
        choices=["random", "cold-disease", "cold-gene", "temporal"],
        required=True,
    )
    parser.add_argument("--seed", type=int, default=13)
    parser.add_argument("--train-frac", type=float, default=0.8)
    parser.add_argument("--valid-frac", type=float, default=0.1)
    parser.add_argument("--test-frac", type=float, default=0.2)
    parser.add_argument("--cutoff-year", type=int)
    parser.add_argument("--valid-year", type=int)
    args = parser.parse_args()

    edges = read_edges(args.edges)
    if args.mode == "random":
        split = make_random_edge_split(
            edges, seed=args.seed, train_frac=args.train_frac, valid_frac=args.valid_frac
        )
    elif args.mode == "cold-disease":
        split = make_cold_disease_split(
            edges, seed=args.seed, test_frac=args.test_frac, valid_frac=args.valid_frac
        )
    elif args.mode == "cold-gene":
        split = make_cold_gene_split(
            edges, seed=args.seed, test_frac=args.test_frac, valid_frac=args.valid_frac
        )
    else:
        if args.cutoff_year is None:
            raise SystemExit("--cutoff-year is required for temporal splits")
        split = make_temporal_split(
            edges, cutoff_year=args.cutoff_year, valid_year=args.valid_year
        )

    write_split(split, args.out)


if __name__ == "__main__":
    main()
