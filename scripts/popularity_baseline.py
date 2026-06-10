#!/usr/bin/env python3
"""Score temporal candidates by train-snapshot gene popularity."""

from __future__ import annotations

import argparse
from pathlib import Path
import sys

import pandas as pd

sys.path.append(str(Path(__file__).resolve().parents[1]))

from scripts.tipu_dgp import KEY_COLUMNS, load_score_candidates


def score_gene_popularity(train_edges: pd.DataFrame, candidates: pd.DataFrame) -> pd.DataFrame:
    gene_degree = train_edges.groupby("gene_id").size().rename("score")
    out = candidates[KEY_COLUMNS].copy()
    out = out.merge(gene_degree, left_on="gene_id", right_index=True, how="left")
    out["score"] = out["score"].fillna(0.0).astype(float)
    out["method_id"] = "popularity_gene_degree"
    out["split"] = "temporal"
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--train-edges", type=Path, required=True)
    parser.add_argument("--score-candidates", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    train_edges = pd.read_csv(args.train_edges, sep="\t", usecols=KEY_COLUMNS)
    candidates = load_score_candidates(args.score_candidates)
    predictions = score_gene_popularity(train_edges, candidates)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    predictions.to_csv(args.out, sep="\t", index=False)
    print(f"wrote popularity predictions to {args.out}")


if __name__ == "__main__":
    main()
