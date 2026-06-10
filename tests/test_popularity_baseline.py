import unittest

import pandas as pd

from scripts.popularity_baseline import score_gene_popularity


class PopularityBaselineTests(unittest.TestCase):
    def test_score_gene_popularity_uses_train_gene_degree(self):
        train_edges = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1"},
                {"disease_id": "D2", "gene_id": "G1"},
                {"disease_id": "D3", "gene_id": "G2"},
            ]
        )
        candidates = pd.DataFrame(
            [
                {"disease_id": "D4", "gene_id": "G1"},
                {"disease_id": "D4", "gene_id": "G2"},
                {"disease_id": "D4", "gene_id": "G3"},
            ]
        )

        scored = score_gene_popularity(train_edges, candidates)

        self.assertEqual(scored["score"].tolist(), [2.0, 1.0, 0.0])
        self.assertEqual(scored["method_id"].unique().tolist(), ["popularity_gene_degree"])


if __name__ == "__main__":
    unittest.main()
