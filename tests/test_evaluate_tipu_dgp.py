import unittest

import pandas as pd

from scripts.evaluate_tipu_dgp import (
    annotate_temporal_labels,
    binary_ranking_metrics,
    eligible_temporal_predictions,
    grouped_ranking_metrics,
    precision_at_k,
)


class EvaluateTipuDgpTests(unittest.TestCase):
    def test_annotate_temporal_labels_marks_new_future_edges(self):
        train = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1"},
                {"disease_id": "D1", "gene_id": "G2"},
            ]
        )
        future = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1"},
                {"disease_id": "D1", "gene_id": "G3"},
            ]
        )
        predictions = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.9},
                {"disease_id": "D1", "gene_id": "G3", "score": 0.8},
                {"disease_id": "D2", "gene_id": "G4", "score": 0.7},
            ]
        )

        out = annotate_temporal_labels(predictions, train, future)

        self.assertEqual(out["is_future_edge"].tolist(), [1, 1, 0])
        self.assertEqual(out["is_new_edge"].tolist(), [0, 1, 0])
        self.assertEqual(out["is_train_edge"].tolist(), [1, 0, 0])

    def test_eligible_temporal_predictions_excludes_train_known_edges(self):
        train = pd.DataFrame([{"disease_id": "D1", "gene_id": "G1"}])
        future = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1"},
                {"disease_id": "D1", "gene_id": "G2"},
            ]
        )
        predictions = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.99},
                {"disease_id": "D1", "gene_id": "G2", "score": 0.8},
                {"disease_id": "D1", "gene_id": "G3", "score": 0.1},
            ]
        )

        annotated = annotate_temporal_labels(predictions, train, future)
        eligible = eligible_temporal_predictions(annotated)

        self.assertEqual(eligible[["disease_id", "gene_id"]].to_dict("records"), [
            {"disease_id": "D1", "gene_id": "G2"},
            {"disease_id": "D1", "gene_id": "G3"},
        ])
        self.assertEqual(binary_ranking_metrics(eligible)["auroc_new_vs_unseen"], 1.0)

    def test_precision_at_k_uses_sorted_scores(self):
        predictions = pd.DataFrame(
            [
                {"score": 0.2, "is_new_edge": 1},
                {"score": 0.9, "is_new_edge": 0},
                {"score": 0.8, "is_new_edge": 1},
            ]
        )

        self.assertEqual(precision_at_k(predictions, k=2), 0.5)

    def test_binary_ranking_metrics_reports_auroc_and_auprc(self):
        predictions = pd.DataFrame(
            [
                {"score": 0.1, "is_new_edge": 0},
                {"score": 0.8, "is_new_edge": 1},
                {"score": 0.7, "is_new_edge": 1},
            ]
        )

        metrics = binary_ranking_metrics(predictions)

        self.assertEqual(metrics["auroc_new_vs_unseen"], 1.0)
        self.assertEqual(metrics["auprc_new_vs_unseen"], 1.0)

    def test_grouped_ranking_metrics_reports_per_disease_ranking(self):
        predictions = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1", "score": 0.9, "is_new_edge": 0},
                {"disease_id": "D1", "gene_id": "G2", "score": 0.8, "is_new_edge": 1},
                {"disease_id": "D1", "gene_id": "G3", "score": 0.1, "is_new_edge": 0},
                {"disease_id": "D2", "gene_id": "G4", "score": 0.7, "is_new_edge": 1},
                {"disease_id": "D2", "gene_id": "G5", "score": 0.3, "is_new_edge": 0},
            ]
        )

        metrics = grouped_ranking_metrics(predictions, hit_ks=[1, 10])

        self.assertEqual(metrics["disease_groups_with_positive"], 2)
        self.assertAlmostEqual(metrics["disease_mean_auroc"], 0.75)
        self.assertAlmostEqual(metrics["disease_mrr"], 0.75)
        self.assertAlmostEqual(metrics["disease_hr_at_1"], 0.5)
        self.assertAlmostEqual(metrics["disease_hr_at_10"], 1.0)
        self.assertAlmostEqual(metrics["disease_map"], 0.75)


if __name__ == "__main__":
    unittest.main()
