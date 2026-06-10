#!/usr/bin/env python3
"""Evaluate TIPU-DGP predictions against temporal Open Targets snapshots."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from sklearn.metrics import average_precision_score, roc_auc_score


KEY_COLUMNS = ["disease_id", "gene_id"]


def annotate_temporal_labels(
    predictions: pd.DataFrame,
    train_edges: pd.DataFrame,
    future_edges: pd.DataFrame,
) -> pd.DataFrame:
    train_pairs = set(train_edges[KEY_COLUMNS].itertuples(index=False, name=None))
    future_pairs = set(future_edges[KEY_COLUMNS].itertuples(index=False, name=None))

    out = predictions.copy()
    keys = list(out[KEY_COLUMNS].itertuples(index=False, name=None))
    out["is_train_edge"] = [1 if key in train_pairs else 0 for key in keys]
    out["is_future_edge"] = [1 if key in future_pairs else 0 for key in keys]
    out["is_new_edge"] = [1 if key in future_pairs and key not in train_pairs else 0 for key in keys]
    return out


def eligible_temporal_predictions(predictions: pd.DataFrame) -> pd.DataFrame:
    """Keep only pairs that were not known in the training snapshot."""
    if "is_train_edge" not in predictions.columns:
        raise ValueError("Predictions must be annotated with is_train_edge before filtering.")
    return predictions[predictions["is_train_edge"] == 0].reset_index(drop=True)


def precision_at_k(predictions: pd.DataFrame, *, k: int) -> float:
    if predictions.empty or k <= 0:
        return 0.0
    top = predictions.sort_values("score", ascending=False).head(k)
    return float(top["is_new_edge"].mean())


def binary_ranking_metrics(predictions: pd.DataFrame) -> dict[str, float]:
    labels = predictions["is_new_edge"]
    if labels.nunique() < 2:
        return {"auroc_new_vs_unseen": float("nan"), "auprc_new_vs_unseen": float("nan")}
    return {
        "auroc_new_vs_unseen": float(roc_auc_score(labels, predictions["score"])),
        "auprc_new_vs_unseen": float(average_precision_score(labels, predictions["score"])),
    }


def grouped_ranking_metrics(predictions: pd.DataFrame, *, hit_ks: list[int]) -> dict[str, float]:
    aucs: list[float] = []
    reciprocal_ranks: list[float] = []
    average_precisions: list[float] = []
    hit_counts = {k: 0 for k in hit_ks}
    n_positive_groups = 0

    for _, group in predictions.groupby("disease_id", sort=False):
        labels = group["is_new_edge"].astype(int)
        if labels.sum() == 0:
            continue
        n_positive_groups += 1
        if labels.nunique() == 2:
            aucs.append(float(roc_auc_score(labels, group["score"])))

        ranked = group.sort_values("score", ascending=False).reset_index(drop=True)
        ranked_labels = ranked["is_new_edge"].astype(int).to_numpy()
        positive_ranks = [idx + 1 for idx, label in enumerate(ranked_labels) if label == 1]
        reciprocal_ranks.append(1.0 / positive_ranks[0])
        for k in hit_ks:
            hit_counts[k] += int(any(rank <= k for rank in positive_ranks))

        precision_sum = 0.0
        positives_seen = 0
        for rank, label in enumerate(ranked_labels, start=1):
            if label == 1:
                positives_seen += 1
                precision_sum += positives_seen / rank
        average_precisions.append(precision_sum / positives_seen)

    out: dict[str, float] = {
        "disease_groups_with_positive": float(n_positive_groups),
        "disease_groups_with_auc": float(len(aucs)),
        "disease_mean_auroc": float(sum(aucs) / len(aucs)) if aucs else float("nan"),
        "disease_mrr": float(sum(reciprocal_ranks) / len(reciprocal_ranks)) if reciprocal_ranks else float("nan"),
        "disease_map": float(sum(average_precisions) / len(average_precisions)) if average_precisions else float("nan"),
    }
    for k in hit_ks:
        out[f"disease_hr_at_{k}"] = (
            float(hit_counts[k] / n_positive_groups) if n_positive_groups else float("nan")
        )
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--predictions", type=Path, required=True)
    parser.add_argument("--train-edges", type=Path, required=True)
    parser.add_argument("--future-edges", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--k", type=int, nargs="+", default=[10, 100, 1000])
    args = parser.parse_args()

    predictions = pd.read_csv(args.predictions, sep="\t")
    train_edges = pd.read_csv(args.train_edges, sep="\t", usecols=KEY_COLUMNS)
    future_edges = pd.read_csv(args.future_edges, sep="\t", usecols=KEY_COLUMNS)
    annotated = annotate_temporal_labels(predictions, train_edges, future_edges)
    eligible = eligible_temporal_predictions(annotated)

    rows = [
        {"metric": "n_predictions", "value": len(annotated)},
        {"metric": "n_excluded_train_edges", "value": int(annotated["is_train_edge"].sum())},
        {"metric": "n_evaluated_predictions", "value": len(eligible)},
        {"metric": "n_future_edges_in_evaluation", "value": int(eligible["is_future_edge"].sum())},
        {"metric": "n_new_edges_in_evaluation", "value": int(eligible["is_new_edge"].sum())},
        {
            "metric": "n_unseen_edges_in_evaluation",
            "value": int(len(eligible) - eligible["is_future_edge"].sum()),
        },
    ]
    rows.extend(
        {"metric": metric, "value": value}
        for metric, value in binary_ranking_metrics(eligible).items()
    )
    disease_hit_ks = sorted(set(args.k) | {1, 10})
    rows.extend(
        {"metric": metric, "value": value}
        for metric, value in grouped_ranking_metrics(eligible, hit_ks=disease_hit_ks).items()
    )
    rows.extend({"metric": f"precision_new_at_{k}", "value": precision_at_k(eligible, k=k)} for k in args.k)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
    print(f"wrote evaluation to {args.out}")


if __name__ == "__main__":
    main()
