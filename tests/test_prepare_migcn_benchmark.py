import unittest
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from scripts.prepare_migcn_benchmark import prepare_migcn_dataset


class PrepareMigcnBenchmarkTests(unittest.TestCase):
    def test_prepare_migcn_dataset_writes_numeric_graph_files_and_score_pairs(self):
        train_edges = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.9},
                {"disease_id": "D1", "gene_id": "G2", "score": 0.8},
                {"disease_id": "D2", "gene_id": "G2", "score": 0.7},
            ]
        )
        future_edges = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.9},
                {"disease_id": "D1", "gene_id": "G3", "score": 0.4},
                {"disease_id": "D3", "gene_id": "G4", "score": 0.3},
            ]
        )
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            train_path = tmp_path / "train.tsv"
            future_path = tmp_path / "future.tsv"
            out_dir = tmp_path / "migcn"
            train_edges.to_csv(train_path, sep="\t", index=False)
            future_edges.to_csv(future_path, sep="\t", index=False)

            stats = prepare_migcn_dataset(
                train_edges_path=train_path,
                future_edges_path=future_path,
                out_dir=out_dir,
                max_train_positives=None,
                max_score_pairs=None,
                max_neighbors=2,
                seed=7,
            )

            self.assertEqual(stats["n_train_edges"], 3)
            self.assertEqual(stats["n_score_pairs"], 3)
            self.assertTrue((out_dir / "train.txt").exists())
            self.assertTrue((out_dir / "test.txt").exists())
            self.assertTrue((out_dir / "item_graph.txt").exists())
            self.assertTrue((out_dir / "user_graph.txt").exists())

            train_lines = (out_dir / "train.txt").read_text().strip().splitlines()
            self.assertEqual(train_lines[0], "0 0 1")
            self.assertEqual(train_lines[1], "1 1")

            score_pairs = pd.read_csv(out_dir / "score_pairs.tsv", sep="\t")
            self.assertEqual(
                score_pairs.columns.tolist(),
                ["disease_idx", "gene_idx", "disease_id", "gene_id"],
            )
            self.assertEqual(score_pairs[["disease_id", "gene_id"]].to_dict("records")[1], {"disease_id": "D1", "gene_id": "G3"})

    def test_prepare_migcn_dataset_uses_external_score_candidates(self):
        train_edges = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.9},
                {"disease_id": "D2", "gene_id": "G2", "score": 0.7},
            ]
        )
        future_edges = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.9},
                {"disease_id": "D1", "gene_id": "G3", "score": 0.4},
            ]
        )
        candidates = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G3", "label": 1},
                {"disease_id": "D1", "gene_id": "G4", "label": 0},
            ]
        )
        with TemporaryDirectory() as tmp:
            tmp_path = Path(tmp)
            train_path = tmp_path / "train.tsv"
            future_path = tmp_path / "future.tsv"
            candidates_path = tmp_path / "candidates.tsv"
            out_dir = tmp_path / "migcn"
            train_edges.to_csv(train_path, sep="\t", index=False)
            future_edges.to_csv(future_path, sep="\t", index=False)
            candidates.to_csv(candidates_path, sep="\t", index=False)

            stats = prepare_migcn_dataset(
                train_edges_path=train_path,
                future_edges_path=future_path,
                out_dir=out_dir,
                max_train_positives=None,
                max_score_pairs=None,
                score_candidates_path=candidates_path,
                max_neighbors=2,
                seed=7,
            )

            score_pairs = pd.read_csv(out_dir / "score_pairs.tsv", sep="\t")
            self.assertEqual(stats["n_score_pairs"], 2)
            self.assertEqual(score_pairs[["disease_id", "gene_id"]].to_dict("records"), [
                {"disease_id": "D1", "gene_id": "G3"},
                {"disease_id": "D1", "gene_id": "G4"},
            ])


if __name__ == "__main__":
    unittest.main()
