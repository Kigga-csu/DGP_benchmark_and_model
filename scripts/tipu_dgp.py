#!/usr/bin/env python3
"""Minimal TIPU-DGP utilities for temporal PU disease-gene ranking."""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import TruncatedSVD
from xgboost import XGBClassifier


KEY_COLUMNS = ["disease_id", "gene_id"]
FEATURE_COLUMNS = [
    "disease_degree",
    "gene_degree",
    "disease_hpo_count",
    "gene_hpo_count",
    "hpo_overlap_count",
    "hpo_jaccard",
    "disease_go_count",
    "gene_go_count",
    "go_overlap_count",
    "go_jaccard",
    "graph_path_count",
    "graph_ra_score",
    "graph_disease_sim_max",
    "graph_gene_sim_max",
    "svd_dot_score",
]


@dataclass(frozen=True)
class TemporalEdges:
    train_edges: pd.DataFrame
    future_edges: pd.DataFrame
    new_edges: pd.DataFrame


def build_temporal_edges(train_edges: pd.DataFrame, future_edges: pd.DataFrame) -> TemporalEdges:
    train = _dedupe_edges(train_edges)
    future = _dedupe_edges(future_edges)

    train_keys = set(train[KEY_COLUMNS].itertuples(index=False, name=None))
    is_new = [
        (row.disease_id, row.gene_id) not in train_keys
        for row in future[KEY_COLUMNS].itertuples(index=False)
    ]
    return TemporalEdges(train_edges=train, future_edges=future, new_edges=future.loc[is_new].reset_index(drop=True))


def sample_pu_training_pairs(
    train_edges: pd.DataFrame,
    *,
    gene_universe: list[str],
    unlabeled_per_positive: int = 5,
    seed: int = 13,
) -> pd.DataFrame:
    positives = _dedupe_edges(train_edges)[KEY_COLUMNS].copy()
    positives["label"] = 1
    positives["sample_weight"] = 1.0

    positive_pairs = set(positives[KEY_COLUMNS].itertuples(index=False, name=None))
    rng = np.random.default_rng(seed)
    unlabeled_rows: list[dict[str, object]] = []

    for disease_id, group in positives.groupby("disease_id", sort=True):
        n_needed = len(group) * unlabeled_per_positive
        candidates = [
            gene_id
            for gene_id in gene_universe
            if (disease_id, gene_id) not in positive_pairs
        ]
        if not candidates:
            continue
        n_sample = min(n_needed, len(candidates))
        sampled = rng.choice(candidates, size=n_sample, replace=False)
        unlabeled_rows.extend(
            {
                "disease_id": disease_id,
                "gene_id": gene_id,
                "label": 0,
                "sample_weight": 0.3,
            }
            for gene_id in sampled
        )

    unlabeled = pd.DataFrame(unlabeled_rows, columns=["disease_id", "gene_id", "label", "sample_weight"])
    return pd.concat([positives, unlabeled], ignore_index=True)


def limit_edges(edges: pd.DataFrame, *, max_edges: int | None, seed: int) -> pd.DataFrame:
    if max_edges is None or len(edges) <= max_edges:
        return edges.reset_index(drop=True)
    return edges.sample(n=max_edges, random_state=seed).reset_index(drop=True)


def build_pair_features(
    pairs: pd.DataFrame,
    train_edges: pd.DataFrame,
    *,
    hpo_disease_terms: dict[str, set[str]] | None = None,
    hpo_gene_terms: dict[str, set[str]] | None = None,
    go_gene_terms: dict[str, set[str]] | None = None,
    graph_features: bool = False,
    svd_components: int | None = None,
) -> pd.DataFrame:
    train = _dedupe_edges(train_edges)
    disease_degree = train.groupby("disease_id").size().rename("disease_degree")
    gene_degree = train.groupby("gene_id").size().rename("gene_degree")
    prev_scores = train.set_index(KEY_COLUMNS)["score"].to_dict()
    train_pairs = set(train[KEY_COLUMNS].itertuples(index=False, name=None))
    hpo_disease_terms = hpo_disease_terms or {}
    hpo_gene_terms = hpo_gene_terms or {}
    go_gene_terms = go_gene_terms or {}
    go_disease_terms = _build_disease_profile_terms(train, go_gene_terms)
    graph_index = _build_graph_index(train) if graph_features else None
    svd_scores = _build_svd_pair_scores(train, pairs, svd_components) if svd_components else None

    out = pairs.copy()
    out = out.merge(disease_degree, left_on="disease_id", right_index=True, how="left")
    out = out.merge(gene_degree, left_on="gene_id", right_index=True, how="left")
    out["disease_degree"] = out["disease_degree"].fillna(0).astype(int)
    out["gene_degree"] = out["gene_degree"].fillna(0).astype(int)
    out["prev_score"] = [
        float(prev_scores.get((row.disease_id, row.gene_id), 0.0))
        for row in out[KEY_COLUMNS].itertuples(index=False)
    ]
    out["seen_in_train"] = [
        1 if (row.disease_id, row.gene_id) in train_pairs else 0
        for row in out[KEY_COLUMNS].itertuples(index=False)
    ]
    hpo_features = [
        _hpo_pair_features(row.disease_id, row.gene_id, hpo_disease_terms, hpo_gene_terms)
        for row in out[KEY_COLUMNS].itertuples(index=False)
    ]
    out["disease_hpo_count"] = [item[0] for item in hpo_features]
    out["gene_hpo_count"] = [item[1] for item in hpo_features]
    out["hpo_overlap_count"] = [item[2] for item in hpo_features]
    out["hpo_jaccard"] = [item[3] for item in hpo_features]
    go_features = [
        _term_pair_features(row.disease_id, row.gene_id, go_disease_terms, go_gene_terms)
        for row in out[KEY_COLUMNS].itertuples(index=False)
    ]
    out["disease_go_count"] = [item[0] for item in go_features]
    out["gene_go_count"] = [item[1] for item in go_features]
    out["go_overlap_count"] = [item[2] for item in go_features]
    out["go_jaccard"] = [item[3] for item in go_features]
    graph_rows = [
        _graph_pair_features(row.disease_id, row.gene_id, graph_index)
        for row in out[KEY_COLUMNS].itertuples(index=False)
    ]
    out["graph_path_count"] = [item[0] for item in graph_rows]
    out["graph_ra_score"] = [item[1] for item in graph_rows]
    out["graph_disease_sim_max"] = [item[2] for item in graph_rows]
    out["graph_gene_sim_max"] = [item[3] for item in graph_rows]
    out["svd_dot_score"] = svd_scores if svd_scores is not None else 0.0
    return out


def train_xgb_ranker_like_classifier(feature_table: pd.DataFrame, *, seed: int = 13) -> XGBClassifier:
    model = XGBClassifier(
        n_estimators=120,
        max_depth=3,
        learning_rate=0.05,
        subsample=0.9,
        colsample_bytree=0.9,
        eval_metric="logloss",
        random_state=seed,
        n_jobs=2,
    )
    model.fit(
        feature_table[FEATURE_COLUMNS],
        feature_table["label"],
        sample_weight=feature_table.get("sample_weight"),
    )
    return model


def score_pairs(model: XGBClassifier, feature_table: pd.DataFrame) -> pd.DataFrame:
    out = feature_table[KEY_COLUMNS].copy()
    out["score"] = model.predict_proba(feature_table[FEATURE_COLUMNS])[:, 1]
    return out


def read_edges(path: Path) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t")


def load_score_candidates(path: Path) -> pd.DataFrame:
    candidates = pd.read_csv(path, sep="\t", usecols=KEY_COLUMNS)
    return candidates.drop_duplicates(KEY_COLUMNS).reset_index(drop=True)


def write_edges(edges: pd.DataFrame, path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    edges.to_csv(path, sep="\t", index=False)


def load_gene_id_map(path: Path) -> dict[str, str]:
    mapping = pd.read_csv(path, sep="\t", dtype=str)
    gene_column = "gene_id" if "gene_id" in mapping.columns else "ensembl_gene_id"
    required = {gene_column, "ncbi_gene_id"}
    missing = required - set(mapping.columns)
    if missing:
        raise ValueError(f"Missing required columns in gene map: {', '.join(sorted(missing))}")
    mapping = mapping.dropna(subset=[gene_column, "ncbi_gene_id"])
    return dict(zip(mapping[gene_column].astype(str), mapping["ncbi_gene_id"].astype(str)))


def build_hgnc_gene_id_map(hgnc_table: pd.DataFrame) -> dict[str, str]:
    missing = {"ensembl_gene_id", "entrez_id"} - set(hgnc_table.columns)
    if missing:
        raise ValueError(f"Missing required HGNC columns: {', '.join(sorted(missing))}")
    mapping = hgnc_table[["ensembl_gene_id", "entrez_id"]].dropna()
    return dict(zip(mapping["ensembl_gene_id"].astype(str), mapping["entrez_id"].astype(str)))


def load_hpo_disease_terms(path: Path) -> dict[str, set[str]]:
    annotations = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    missing = {"database_id", "hpo_id"} - set(annotations.columns)
    if missing:
        raise ValueError(f"Missing required HPO disease columns: {', '.join(sorted(missing))}")
    if "qualifier" in annotations.columns:
        annotations = annotations[annotations["qualifier"].fillna("") != "NOT"]

    terms: dict[str, set[str]] = {}
    for row in annotations[["database_id", "hpo_id"]].dropna().itertuples(index=False):
        disease_ref = _normalize_disease_ref(row.database_id)
        if disease_ref:
            terms.setdefault(disease_ref, set()).add(str(row.hpo_id))
    return terms


def load_open_targets_disease_hpo_terms(
    disease_metadata: Path,
    hpo_disease_terms: dict[str, set[str]],
) -> dict[str, set[str]]:
    metadata = _read_parquet_path(disease_metadata, columns=["id", "dbXRefs"])
    out: dict[str, set[str]] = {}
    for row in metadata.itertuples(index=False):
        disease_terms: set[str] = set()
        for ref in _iter_refs(row.dbXRefs):
            normalized_ref = _normalize_disease_ref(ref)
            if normalized_ref in hpo_disease_terms:
                disease_terms.update(hpo_disease_terms[normalized_ref])
        if disease_terms:
            out[str(row.id)] = disease_terms
    return out


def load_hpo_gene_terms_for_gene_ids(
    path: Path,
    gene_id_to_ncbi: dict[str, str],
) -> dict[str, set[str]]:
    annotations = pd.read_csv(path, sep="\t", comment="#", dtype=str)
    missing = {"ncbi_gene_id", "hpo_id"} - set(annotations.columns)
    if missing:
        raise ValueError(f"Missing required HPO gene columns: {', '.join(sorted(missing))}")

    ncbi_to_gene_ids: dict[str, list[str]] = {}
    for gene_id, ncbi_gene_id in gene_id_to_ncbi.items():
        ncbi_to_gene_ids.setdefault(str(ncbi_gene_id), []).append(str(gene_id))

    terms: dict[str, set[str]] = {}
    for row in annotations[["ncbi_gene_id", "hpo_id"]].dropna().itertuples(index=False):
        for gene_id in ncbi_to_gene_ids.get(str(row.ncbi_gene_id), []):
            terms.setdefault(gene_id, set()).add(str(row.hpo_id))
    return terms


def load_open_targets_gene_go_terms(target_metadata: Path) -> dict[str, set[str]]:
    metadata = _read_parquet_path(target_metadata, columns=["id", "go"])
    terms: dict[str, set[str]] = {}
    for row in metadata.itertuples(index=False):
        go_terms = set(_iter_go_ids(row.go))
        if go_terms:
            terms[str(row.id)] = go_terms
    return terms


def _dedupe_edges(edges: pd.DataFrame) -> pd.DataFrame:
    missing = set(KEY_COLUMNS) - set(edges.columns)
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(sorted(missing))}")
    out = edges.copy()
    if "score" not in out.columns:
        out["score"] = 1.0
    return out.sort_values("score", ascending=False).drop_duplicates(KEY_COLUMNS).reset_index(drop=True)


def _hpo_pair_features(
    disease_id: str,
    gene_id: str,
    hpo_disease_terms: dict[str, set[str]],
    hpo_gene_terms: dict[str, set[str]],
) -> tuple[int, int, int, float]:
    disease_terms = hpo_disease_terms.get(str(disease_id), set())
    gene_terms = hpo_gene_terms.get(str(gene_id), set())
    overlap = disease_terms & gene_terms
    union = disease_terms | gene_terms
    jaccard = len(overlap) / len(union) if union else 0.0
    return len(disease_terms), len(gene_terms), len(overlap), jaccard


def _term_pair_features(
    disease_id: str,
    gene_id: str,
    disease_terms_by_id: dict[str, set[str]],
    gene_terms_by_id: dict[str, set[str]],
) -> tuple[int, int, int, float]:
    disease_terms = disease_terms_by_id.get(str(disease_id), set())
    gene_terms = gene_terms_by_id.get(str(gene_id), set())
    overlap = disease_terms & gene_terms
    union = disease_terms | gene_terms
    jaccard = len(overlap) / len(union) if union else 0.0
    return len(disease_terms), len(gene_terms), len(overlap), jaccard


def _build_disease_profile_terms(
    train_edges: pd.DataFrame,
    gene_terms_by_id: dict[str, set[str]],
) -> dict[str, set[str]]:
    profiles: dict[str, set[str]] = {}
    if not gene_terms_by_id:
        return profiles
    for row in train_edges[KEY_COLUMNS].itertuples(index=False):
        terms = gene_terms_by_id.get(str(row.gene_id))
        if terms:
            profiles.setdefault(str(row.disease_id), set()).update(terms)
    return profiles


def _build_graph_index(train_edges: pd.DataFrame) -> dict[str, dict[str, set[str]]]:
    disease_to_genes: dict[str, set[str]] = {}
    gene_to_diseases: dict[str, set[str]] = {}
    for row in train_edges[KEY_COLUMNS].itertuples(index=False):
        disease_id = str(row.disease_id)
        gene_id = str(row.gene_id)
        disease_to_genes.setdefault(disease_id, set()).add(gene_id)
        gene_to_diseases.setdefault(gene_id, set()).add(disease_id)
    return {"disease_to_genes": disease_to_genes, "gene_to_diseases": gene_to_diseases}


def _graph_pair_features(
    disease_id: str,
    gene_id: str,
    graph_index: dict[str, dict[str, set[str]]] | None,
) -> tuple[int, float, float, float]:
    if graph_index is None:
        return 0, 0.0, 0.0, 0.0
    disease_id = str(disease_id)
    gene_id = str(gene_id)
    disease_to_genes = graph_index["disease_to_genes"]
    gene_to_diseases = graph_index["gene_to_diseases"]
    disease_genes = disease_to_genes.get(disease_id, set()) - {gene_id}
    gene_diseases = gene_to_diseases.get(gene_id, set()) - {disease_id}

    path_count = 0
    ra_score = 0.0
    disease_sim_max = 0.0
    for neighbor_disease in gene_diseases:
        neighbor_genes = disease_to_genes.get(neighbor_disease, set())
        shared_genes = disease_genes & neighbor_genes
        path_count += len(shared_genes)
        disease_sim_max = max(disease_sim_max, _jaccard(disease_genes, neighbor_genes))
        disease_degree = max(len(disease_to_genes.get(neighbor_disease, set())), 1)
        for shared_gene in shared_genes:
            gene_degree = max(len(gene_to_diseases.get(shared_gene, set())), 1)
            ra_score += 1.0 / (disease_degree * gene_degree)

    gene_sim_max = 0.0
    candidate_diseases = gene_to_diseases.get(gene_id, set()) - {disease_id}
    for neighbor_gene in disease_genes:
        neighbor_diseases = gene_to_diseases.get(neighbor_gene, set())
        gene_sim_max = max(gene_sim_max, _jaccard(candidate_diseases, neighbor_diseases))

    return path_count, ra_score, disease_sim_max, gene_sim_max


def _jaccard(left: set[str], right: set[str]) -> float:
    union = left | right
    if not union:
        return 0.0
    return len(left & right) / len(union)


def _build_svd_pair_scores(
    train_edges: pd.DataFrame,
    pairs: pd.DataFrame,
    n_components: int | None,
) -> np.ndarray:
    if not n_components:
        return np.zeros(len(pairs), dtype=float)
    diseases = sorted(set(train_edges["disease_id"]))
    genes = sorted(set(train_edges["gene_id"]))
    if len(diseases) < 2 or len(genes) < 2:
        return np.zeros(len(pairs), dtype=float)
    disease_to_idx = {disease_id: idx for idx, disease_id in enumerate(diseases)}
    gene_to_idx = {gene_id: idx for idx, gene_id in enumerate(genes)}
    rows = train_edges["disease_id"].map(disease_to_idx).to_numpy()
    cols = train_edges["gene_id"].map(gene_to_idx).to_numpy()
    values = train_edges["score"].astype(float).to_numpy()
    matrix = sparse.csr_matrix((values, (rows, cols)), shape=(len(diseases), len(genes)))
    usable_components = min(n_components, min(matrix.shape) - 1)
    if usable_components < 1:
        return np.zeros(len(pairs), dtype=float)
    svd = TruncatedSVD(n_components=usable_components, random_state=13)
    disease_embeddings = svd.fit_transform(matrix)
    gene_embeddings = svd.components_.T

    scores = np.zeros(len(pairs), dtype=float)
    for idx, row in enumerate(pairs[KEY_COLUMNS].itertuples(index=False)):
        disease_idx = disease_to_idx.get(row.disease_id)
        gene_idx = gene_to_idx.get(row.gene_id)
        if disease_idx is not None and gene_idx is not None:
            scores[idx] = float(np.dot(disease_embeddings[disease_idx], gene_embeddings[gene_idx]))
    return scores


def _normalize_disease_ref(ref: object) -> str | None:
    if ref is None or pd.isna(ref):
        return None
    text = str(ref).strip()
    if not text:
        return None
    if text.startswith("Orphanet:"):
        return "ORPHA:" + text.split(":", 1)[1]
    if text.startswith("ORPHA:") or text.startswith("OMIM:") or text.startswith("DECIPHER:"):
        return text
    return text


def _iter_refs(refs: object) -> list[str]:
    if refs is None:
        return []
    if isinstance(refs, float) and pd.isna(refs):
        return []
    return [str(ref) for ref in refs]


def _iter_go_ids(go_entries: object) -> list[str]:
    if go_entries is None:
        return []
    if isinstance(go_entries, float) and pd.isna(go_entries):
        return []
    out: list[str] = []
    for entry in go_entries:
        if isinstance(entry, dict) and entry.get("id"):
            out.append(str(entry["id"]))
    return out


def _read_parquet_path(path: Path, *, columns: list[str]) -> pd.DataFrame:
    if path.is_dir():
        frames = [pd.read_parquet(file, columns=columns) for file in sorted(path.glob("*.parquet"))]
        if not frames:
            raise FileNotFoundError(f"No parquet files found in {path}")
        return pd.concat(frames, ignore_index=True)
    return pd.read_parquet(path, columns=columns)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--train-edges", type=Path, required=True)
    parser.add_argument("--future-edges", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--unlabeled-per-positive", type=int, default=5)
    parser.add_argument("--max-train-positives", type=int)
    parser.add_argument("--max-score-pairs", type=int)
    parser.add_argument("--score-candidates", type=Path)
    parser.add_argument("--hpo-disease-annotations", type=Path)
    parser.add_argument("--hpo-gene-annotations", type=Path)
    parser.add_argument("--disease-metadata-dir", type=Path)
    parser.add_argument("--target-metadata-dir", type=Path)
    parser.add_argument("--gene-id-map", type=Path)
    parser.add_argument("--graph-features", action="store_true")
    parser.add_argument("--svd-components", type=int)
    parser.add_argument("--seed", type=int, default=13)
    args = parser.parse_args()

    train_edges = read_edges(args.train_edges)
    future_edges = read_edges(args.future_edges)
    split = build_temporal_edges(train_edges, future_edges)
    train_edges_limited = limit_edges(
        split.train_edges,
        max_edges=args.max_train_positives,
        seed=args.seed,
    )
    if args.score_candidates:
        score_edges_limited = load_score_candidates(args.score_candidates)
    else:
        score_edges_limited = limit_edges(
            split.future_edges,
            max_edges=args.max_score_pairs,
            seed=args.seed + 1,
        )
    gene_universe = sorted(set(split.future_edges["gene_id"]) | set(split.train_edges["gene_id"]))
    hpo_disease_terms: dict[str, set[str]] = {}
    hpo_gene_terms: dict[str, set[str]] = {}
    go_gene_terms: dict[str, set[str]] = {}
    if args.hpo_disease_annotations and args.disease_metadata_dir:
        hpo_disease_terms = load_open_targets_disease_hpo_terms(
            args.disease_metadata_dir,
            load_hpo_disease_terms(args.hpo_disease_annotations),
        )
    elif args.hpo_disease_annotations:
        print("Skipping HPO disease features: --disease-metadata-dir is required.", file=sys.stderr)

    if args.hpo_gene_annotations and args.gene_id_map:
        hpo_gene_terms = load_hpo_gene_terms_for_gene_ids(
            args.hpo_gene_annotations,
            load_gene_id_map(args.gene_id_map),
        )
    elif args.hpo_gene_annotations:
        print("Skipping HPO gene features: --gene-id-map is required.", file=sys.stderr)

    if args.target_metadata_dir:
        go_gene_terms = load_open_targets_gene_go_terms(args.target_metadata_dir)

    train_pairs = sample_pu_training_pairs(
        train_edges_limited,
        gene_universe=gene_universe,
        unlabeled_per_positive=args.unlabeled_per_positive,
        seed=args.seed,
    )
    train_features = build_pair_features(
        train_pairs,
        train_edges_limited,
        hpo_disease_terms=hpo_disease_terms,
        hpo_gene_terms=hpo_gene_terms,
        go_gene_terms=go_gene_terms,
        graph_features=args.graph_features,
        svd_components=args.svd_components,
    )
    model = train_xgb_ranker_like_classifier(train_features, seed=args.seed)

    scored_pairs = build_pair_features(
        score_edges_limited[KEY_COLUMNS],
        train_edges_limited,
        hpo_disease_terms=hpo_disease_terms,
        hpo_gene_terms=hpo_gene_terms,
        go_gene_terms=go_gene_terms,
        graph_features=args.graph_features,
        svd_components=args.svd_components,
    )
    predictions = score_pairs(model, scored_pairs)
    if args.svd_components and (hpo_disease_terms or hpo_gene_terms):
        method_id = "tipu_dgp_v0_4_hpo_svd"
    elif args.svd_components:
        method_id = "tipu_dgp_v0_4_svd"
    elif args.graph_features and (hpo_disease_terms or hpo_gene_terms):
        method_id = "tipu_dgp_v0_3_hpo_graph"
    elif args.graph_features:
        method_id = "tipu_dgp_v0_3_graph"
    elif go_gene_terms and (hpo_disease_terms or hpo_gene_terms):
        method_id = "tipu_dgp_v0_2_hpo_go"
    elif go_gene_terms:
        method_id = "tipu_dgp_v0_2_go"
    elif hpo_disease_terms or hpo_gene_terms:
        method_id = "tipu_dgp_v0_1_hpo"
    else:
        method_id = "tipu_dgp_v0"
    predictions["method_id"] = method_id
    predictions["split"] = "temporal"
    write_edges(predictions, args.out)


if __name__ == "__main__":
    main()
