import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from scripts.tipu_dgp import (
    build_hgnc_gene_id_map,
    build_pair_features,
    build_temporal_edges,
    load_score_candidates,
    load_gene_id_map,
    load_hpo_disease_terms,
    load_hpo_gene_terms_for_gene_ids,
    load_open_targets_gene_go_terms,
    load_open_targets_disease_hpo_terms,
    limit_edges,
    sample_pu_training_pairs,
)


class TipuDgpTests(unittest.TestCase):
    def setUp(self):
        self.edges_25 = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.8},
                {"disease_id": "D1", "gene_id": "G2", "score": 0.5},
                {"disease_id": "D2", "gene_id": "G2", "score": 0.7},
            ]
        )
        self.edges_26 = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.9},
                {"disease_id": "D1", "gene_id": "G2", "score": 0.6},
                {"disease_id": "D2", "gene_id": "G2", "score": 0.8},
                {"disease_id": "D1", "gene_id": "G3", "score": 0.4},
                {"disease_id": "D3", "gene_id": "G4", "score": 0.3},
            ]
        )

    def test_build_temporal_edges_finds_future_new_pairs(self):
        split = build_temporal_edges(self.edges_25, self.edges_26)

        self.assertCountEqual(
            split.train_edges[["disease_id", "gene_id"]].itertuples(index=False, name=None),
            [("D1", "G1"), ("D1", "G2"), ("D2", "G2")],
        )
        self.assertCountEqual(
            split.new_edges[["disease_id", "gene_id"]].itertuples(index=False, name=None),
            [("D1", "G3"), ("D3", "G4")],
        )

    def test_sample_pu_training_pairs_includes_positive_and_unlabeled_rows(self):
        pairs = sample_pu_training_pairs(
            self.edges_25,
            gene_universe=["G1", "G2", "G3", "G4"],
            unlabeled_per_positive=1,
            seed=11,
        )

        self.assertEqual(set(pairs["label"]), {0, 1})
        self.assertEqual(len(pairs[pairs["label"] == 1]), len(self.edges_25))
        train_pairs = set(self.edges_25[["disease_id", "gene_id"]].itertuples(index=False, name=None))
        unlabeled_pairs = set(
            pairs[pairs["label"] == 0][["disease_id", "gene_id"]].itertuples(index=False, name=None)
        )
        self.assertTrue(train_pairs.isdisjoint(unlabeled_pairs))

    def test_build_pair_features_uses_training_degrees_and_previous_scores(self):
        pairs = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "label": 1},
                {"disease_id": "D1", "gene_id": "G3", "label": 0},
            ]
        )

        features = build_pair_features(pairs, self.edges_25)

        row_g1 = features[features["gene_id"] == "G1"].iloc[0]
        row_g3 = features[features["gene_id"] == "G3"].iloc[0]
        self.assertEqual(row_g1["disease_degree"], 2)
        self.assertEqual(row_g1["gene_degree"], 1)
        self.assertEqual(row_g1["prev_score"], 0.8)
        self.assertEqual(row_g1["seen_in_train"], 1)
        self.assertEqual(row_g3["prev_score"], 0.0)
        self.assertEqual(row_g3["seen_in_train"], 0)

    def test_limit_edges_keeps_seeded_sample_when_limit_is_smaller(self):
        limited = limit_edges(self.edges_26, max_edges=2, seed=3)

        self.assertEqual(len(limited), 2)
        self.assertEqual(set(limited.columns), set(self.edges_26.columns))

    def test_limit_edges_returns_all_edges_when_limit_is_none(self):
        limited = limit_edges(self.edges_26, max_edges=None, seed=3)

        self.assertEqual(len(limited), len(self.edges_26))

    def test_load_score_candidates_reads_key_columns_only(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "candidates.tsv"
            pd.DataFrame(
                [
                    {"disease_id": "D1", "gene_id": "G3", "label": 1},
                    {"disease_id": "D2", "gene_id": "G4", "label": 0},
                ]
            ).to_csv(path, sep="\t", index=False)

            candidates = load_score_candidates(path)

            self.assertEqual(candidates.columns.tolist(), ["disease_id", "gene_id"])
            self.assertEqual(len(candidates), 2)

    def test_hpo_feature_maps_open_targets_refs_and_gene_id_map(self):
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            hpoa_path = tmp_path / "phenotype.hpoa"
            gene_hpo_path = tmp_path / "genes_to_phenotype.txt"
            gene_map_path = tmp_path / "gene_map.tsv"
            disease_dir = tmp_path / "disease"
            disease_dir.mkdir()

            pd.DataFrame(
                [
                    {"database_id": "OMIM:1", "qualifier": "", "hpo_id": "HP:0000001"},
                    {"database_id": "ORPHA:2", "qualifier": "", "hpo_id": "HP:0000002"},
                    {"database_id": "OMIM:1", "qualifier": "NOT", "hpo_id": "HP:9999999"},
                ]
            ).to_csv(hpoa_path, sep="\t", index=False)
            pd.DataFrame(
                [
                    {
                        "ncbi_gene_id": "10",
                        "gene_symbol": "-",
                        "hpo_id": "HP:0000002",
                        "hpo_name": "term",
                        "frequency": "-",
                        "disease_id": "OMIM:1",
                    },
                    {
                        "ncbi_gene_id": "10",
                        "gene_symbol": "-",
                        "hpo_id": "HP:0000003",
                        "hpo_name": "term",
                        "frequency": "-",
                        "disease_id": "OMIM:1",
                    },
                ]
            ).to_csv(gene_hpo_path, sep="\t", index=False)
            pd.DataFrame(
                [
                    {"gene_id": "ENSG1", "ncbi_gene_id": "10"},
                    {"gene_id": "ENSG2", "ncbi_gene_id": "99"},
                ]
            ).to_csv(gene_map_path, sep="\t", index=False)
            pd.DataFrame(
                [
                    {"id": "D1", "dbXRefs": ["OMIM:1", "Orphanet:2"]},
                    {"id": "D2", "dbXRefs": []},
                ]
            ).to_parquet(disease_dir / "disease.parquet")

            hpo_disease_terms = load_hpo_disease_terms(hpoa_path)
            disease_terms = load_open_targets_disease_hpo_terms(disease_dir, hpo_disease_terms)
            gene_terms = load_hpo_gene_terms_for_gene_ids(gene_hpo_path, load_gene_id_map(gene_map_path))
            pairs = pd.DataFrame(
                [
                    {"disease_id": "D1", "gene_id": "ENSG1"},
                    {"disease_id": "D2", "gene_id": "ENSG2"},
                ]
            )

            features = build_pair_features(
                pairs,
                self.edges_25,
                hpo_disease_terms=disease_terms,
                hpo_gene_terms=gene_terms,
            )

            supported = features[features["disease_id"] == "D1"].iloc[0]
            unsupported = features[features["disease_id"] == "D2"].iloc[0]
            self.assertEqual(supported["disease_hpo_count"], 2)
            self.assertEqual(supported["gene_hpo_count"], 2)
            self.assertEqual(supported["hpo_overlap_count"], 1)
            self.assertAlmostEqual(supported["hpo_jaccard"], 1 / 3)
            self.assertEqual(unsupported["hpo_overlap_count"], 0)

    def test_build_hgnc_gene_id_map_uses_ensembl_and_entrez_columns(self):
        hgnc = pd.DataFrame(
            [
                {"ensembl_gene_id": "ENSG1", "entrez_id": "10"},
                {"ensembl_gene_id": "ENSG2", "entrez_id": None},
            ]
        )

        mapping = build_hgnc_gene_id_map(hgnc)

        self.assertEqual(mapping, {"ENSG1": "10"})

    def test_go_features_compare_candidate_gene_to_training_disease_profile(self):
        with TemporaryDirectory() as tmp:
            target_dir = Path(tmp) / "target"
            target_dir.mkdir()
            pd.DataFrame(
                [
                    {"id": "G1", "go": [{"id": "GO:1"}, {"id": "GO:2"}]},
                    {"id": "G2", "go": [{"id": "GO:2"}, {"id": "GO:3"}]},
                    {"id": "G3", "go": [{"id": "GO:2"}, {"id": "GO:4"}]},
                    {"id": "G4", "go": None},
                ]
            ).to_parquet(target_dir / "target.parquet")
            pairs = pd.DataFrame(
                [
                    {"disease_id": "D1", "gene_id": "G3"},
                    {"disease_id": "D2", "gene_id": "G4"},
                ]
            )

            features = build_pair_features(
                pairs,
                self.edges_25,
                go_gene_terms=load_open_targets_gene_go_terms(target_dir),
            )

            supported = features[features["gene_id"] == "G3"].iloc[0]
            unsupported = features[features["gene_id"] == "G4"].iloc[0]
            self.assertEqual(supported["disease_go_count"], 3)
            self.assertEqual(supported["gene_go_count"], 2)
            self.assertEqual(supported["go_overlap_count"], 1)
            self.assertAlmostEqual(supported["go_jaccard"], 1 / 4)
            self.assertEqual(unsupported["go_overlap_count"], 0)

    def test_graph_features_use_train_only_projection_without_direct_edge(self):
        train_edges = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.9},
                {"disease_id": "D1", "gene_id": "G2", "score": 0.8},
                {"disease_id": "D2", "gene_id": "G2", "score": 0.7},
                {"disease_id": "D2", "gene_id": "G3", "score": 0.6},
                {"disease_id": "D3", "gene_id": "G3", "score": 0.5},
                {"disease_id": "D3", "gene_id": "G4", "score": 0.4},
            ]
        )
        pairs = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G3"},
                {"disease_id": "D1", "gene_id": "G4"},
                {"disease_id": "D1", "gene_id": "G2"},
            ]
        )

        features = build_pair_features(pairs, train_edges, graph_features=True)

        connected = features[features["gene_id"] == "G3"].iloc[0]
        disconnected = features[features["gene_id"] == "G4"].iloc[0]
        direct_edge = features[features["gene_id"] == "G2"].iloc[0]
        self.assertEqual(connected["graph_path_count"], 1)
        self.assertAlmostEqual(connected["graph_ra_score"], 0.25)
        self.assertAlmostEqual(connected["graph_disease_sim_max"], 1 / 3)
        self.assertAlmostEqual(connected["graph_gene_sim_max"], 1 / 3)
        self.assertEqual(disconnected["graph_path_count"], 0)
        self.assertEqual(disconnected["graph_ra_score"], 0.0)
        self.assertLess(direct_edge["graph_disease_sim_max"], 1.0)

    def test_svd_feature_scores_pairs_from_train_graph(self):
        train_edges = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 1.0},
                {"disease_id": "D1", "gene_id": "G2", "score": 1.0},
                {"disease_id": "D2", "gene_id": "G2", "score": 1.0},
            ]
        )
        pairs = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1"},
                {"disease_id": "D3", "gene_id": "G4"},
            ]
        )

        features = build_pair_features(pairs, train_edges, svd_components=2)

        known = features[features["gene_id"] == "G1"].iloc[0]
        unseen = features[features["gene_id"] == "G4"].iloc[0]
        self.assertGreater(known["svd_dot_score"], 0.0)
        self.assertEqual(unseen["svd_dot_score"], 0.0)


if __name__ == "__main__":
    unittest.main()
