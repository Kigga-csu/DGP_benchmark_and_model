#!/usr/bin/env python3
"""Prepare Open Targets temporal samples in MiGCN's train/test graph format."""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from pathlib import Path
import sys

import pandas as pd

sys.path.append(str(Path(__file__).resolve().parents[1]))

from scripts.tipu_dgp import KEY_COLUMNS, build_temporal_edges, limit_edges, load_score_candidates


def prepare_migcn_dataset(
    *,
    train_edges_path: Path,
    future_edges_path: Path,
    out_dir: Path,
    max_train_positives: int | None,
    max_score_pairs: int | None,
    score_candidates_path: Path | None = None,
    max_neighbors: int = 20,
    seed: int = 13,
) -> dict[str, int]:
    train_edges = pd.read_csv(train_edges_path, sep="\t")
    future_edges = pd.read_csv(future_edges_path, sep="\t")
    split = build_temporal_edges(train_edges, future_edges)
    train_limited = limit_edges(split.train_edges, max_edges=max_train_positives, seed=seed)
    if score_candidates_path:
        score_limited = load_score_candidates(score_candidates_path)
    else:
        score_limited = limit_edges(split.future_edges, max_edges=max_score_pairs, seed=seed + 1)

    diseases = sorted(set(train_limited["disease_id"]) | set(score_limited["disease_id"]))
    genes = sorted(set(train_limited["gene_id"]) | set(score_limited["gene_id"]))
    disease_to_idx = {disease_id: idx for idx, disease_id in enumerate(diseases)}
    gene_to_idx = {gene_id: idx for idx, gene_id in enumerate(genes)}

    train_numeric = _map_edges(train_limited, disease_to_idx, gene_to_idx)
    score_numeric = _map_edges(score_limited, disease_to_idx, gene_to_idx)

    out_dir.mkdir(parents=True, exist_ok=True)
    _write_grouped_interactions(train_numeric, out_dir / "train.txt")
    _write_grouped_interactions(score_numeric, out_dir / "test.txt")
    _write_graph(_projection_graph(train_numeric, "gene_idx", "disease_idx", max_neighbors), len(genes), out_dir / "item_graph.txt")
    _write_graph(_projection_graph(train_numeric, "disease_idx", "gene_idx", max_neighbors), len(diseases), out_dir / "user_graph.txt")
    _write_maps(disease_to_idx, out_dir / "disease_map.tsv", "disease_id")
    _write_maps(gene_to_idx, out_dir / "gene_map.tsv", "gene_id")
    score_numeric[["disease_idx", "gene_idx", "disease_id", "gene_id"]].to_csv(
        out_dir / "score_pairs.tsv",
        sep="\t",
        index=False,
    )

    return {
        "n_train_edges": len(train_numeric),
        "n_score_pairs": len(score_numeric),
        "n_diseases": len(diseases),
        "n_genes": len(genes),
    }


def _map_edges(edges: pd.DataFrame, disease_to_idx: dict[str, int], gene_to_idx: dict[str, int]) -> pd.DataFrame:
    out = edges[KEY_COLUMNS].copy()
    out["disease_idx"] = out["disease_id"].map(disease_to_idx).astype(int)
    out["gene_idx"] = out["gene_id"].map(gene_to_idx).astype(int)
    return out


def _write_grouped_interactions(edges: pd.DataFrame, path: Path) -> None:
    rows = []
    for disease_idx, group in edges.groupby("disease_idx", sort=True):
        genes = " ".join(str(gene_idx) for gene_idx in sorted(set(group["gene_idx"])))
        if genes:
            rows.append(f"{disease_idx} {genes}")
    path.write_text("\n".join(rows) + "\n")


def _projection_graph(edges: pd.DataFrame, node_col: str, group_col: str, max_neighbors: int) -> dict[int, list[int]]:
    counts: dict[int, Counter[int]] = defaultdict(Counter)
    for _, group in edges.groupby(group_col, sort=False):
        nodes = sorted(set(group[node_col]))
        for source in nodes:
            for target in nodes:
                if source != target:
                    counts[int(source)][int(target)] += 1

    graph: dict[int, list[int]] = {}
    for source, counter in counts.items():
        neighbors = [target for target, _ in counter.most_common(max_neighbors)]
        if neighbors:
            graph[source] = sorted(neighbors)
    return graph


def _write_graph(graph: dict[int, list[int]], n_nodes: int, path: Path) -> None:
    rows = []
    for node in range(n_nodes):
        neighbors = graph.get(node) or [node]
        rows.append(" ".join([str(node), *(str(neighbor) for neighbor in neighbors)]))
    path.write_text("\n".join(rows) + "\n")


def _write_maps(mapping: dict[str, int], path: Path, id_column: str) -> None:
    rows = pd.DataFrame({id_column: list(mapping.keys()), "idx": list(mapping.values())})
    rows.sort_values("idx").to_csv(path, sep="\t", index=False)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--train-edges", type=Path, required=True)
    parser.add_argument("--future-edges", type=Path, required=True)
    parser.add_argument("--out-dir", type=Path, required=True)
    parser.add_argument("--max-train-positives", type=int)
    parser.add_argument("--max-score-pairs", type=int)
    parser.add_argument("--score-candidates", type=Path)
    parser.add_argument("--max-neighbors", type=int, default=20)
    parser.add_argument("--seed", type=int, default=13)
    args = parser.parse_args()

    stats = prepare_migcn_dataset(
        train_edges_path=args.train_edges,
        future_edges_path=args.future_edges,
        out_dir=args.out_dir,
        max_train_positives=args.max_train_positives,
        max_score_pairs=args.max_score_pairs,
        score_candidates_path=args.score_candidates,
        max_neighbors=args.max_neighbors,
        seed=args.seed,
    )
    print(f"wrote MiGCN benchmark dataset to {args.out_dir}: {stats}")


if __name__ == "__main__":
    main()
