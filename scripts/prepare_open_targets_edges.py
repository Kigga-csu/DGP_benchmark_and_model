#!/usr/bin/env python3
"""Normalize Open Targets association parquet directories into GDA edge TSV files."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
import pyarrow.parquet as pq


DISEASE_COLUMNS = ["disease_id", "diseaseId", "disease"]
GENE_COLUMNS = ["gene_id", "target_id", "targetId", "target"]
SCORE_COLUMNS = ["score", "associationScore", "overall_score", "overallScore", "association_score"]


def normalize_association_frame(frame: pd.DataFrame, *, release: str) -> pd.DataFrame:
    disease_col = _first_existing(frame, DISEASE_COLUMNS)
    gene_col = _first_existing(frame, GENE_COLUMNS)
    score_col = _first_existing(frame, SCORE_COLUMNS, required=False)

    out = pd.DataFrame(
        {
            "disease_id": frame[disease_col].astype(str),
            "gene_id": frame[gene_col].astype(str),
            "score": frame[score_col].astype(float) if score_col else 1.0,
            "release": release,
        }
    )
    return (
        out.sort_values("score", ascending=False)
        .drop_duplicates(["disease_id", "gene_id"])
        .reset_index(drop=True)
    )


def read_parquet_dir(path: Path) -> pd.DataFrame:
    parquet_files = sorted(path.glob("*.parquet"))
    if not parquet_files:
        raise ValueError(f"No parquet files found under {path}")
    try:
        frames = []
        for file in parquet_files:
            columns = pq.read_schema(file).names
            keep = _columns_to_read(columns)
            frames.append(pd.read_parquet(file, columns=keep))
    except ImportError as error:
        raise SystemExit(
            "Reading parquet requires pyarrow or fastparquet. Install pyarrow, then rerun this script."
        ) from error
    return pd.concat(frames, ignore_index=True)


def _columns_to_read(columns: list[str]) -> list[str]:
    keep: list[str] = []
    for candidates in (DISEASE_COLUMNS, GENE_COLUMNS, SCORE_COLUMNS):
        for name in candidates:
            if name in columns:
                keep.append(name)
                break
    return keep


def _first_existing(frame: pd.DataFrame, names: list[str], *, required: bool = True) -> str | None:
    for name in names:
        if name in frame.columns:
            return name
    if required:
        raise ValueError(f"None of these columns were found: {', '.join(names)}")
    return None


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--association-dir", type=Path, required=True)
    parser.add_argument("--release", required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    raw = read_parquet_dir(args.association_dir)
    edges = normalize_association_frame(raw, release=args.release)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    edges.to_csv(args.out, sep="\t", index=False)
    print(f"wrote {len(edges)} edges to {args.out}")


if __name__ == "__main__":
    main()
