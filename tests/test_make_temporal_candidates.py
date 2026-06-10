import unittest

import pandas as pd

from scripts.make_temporal_candidates import sample_temporal_candidates


class MakeTemporalCandidatesTests(unittest.TestCase):
    def test_sample_temporal_candidates_excludes_train_edges_and_labels_future_new_only(self):
        train = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1"},
                {"disease_id": "D2", "gene_id": "G2"},
            ]
        )
        future = pd.DataFrame(
            [
                {"disease_id": "D1", "gene_id": "G1"},
                {"disease_id": "D1", "gene_id": "G2"},
                {"disease_id": "D2", "gene_id": "G2"},
            ]
        )

        candidates = sample_temporal_candidates(
            train,
            future,
            gene_universe=["G1", "G2", "G3", "G4"],
            max_new_positives=None,
            unlabeled_per_positive=2,
            seed=5,
        )

        candidate_pairs = set(candidates[["disease_id", "gene_id"]].itertuples(index=False, name=None))
        self.assertNotIn(("D1", "G1"), candidate_pairs)
        self.assertNotIn(("D2", "G2"), candidate_pairs)
        self.assertIn(("D1", "G2"), candidate_pairs)

        labels = {
            (row.disease_id, row.gene_id): row.label
            for row in candidates.itertuples(index=False)
        }
        self.assertEqual(labels[("D1", "G2")], 1)
        self.assertEqual(sum(candidates["label"]), 1)
        self.assertGreaterEqual(len(candidates[candidates["label"] == 0]), 1)
        self.assertTrue(
            set(candidates.columns).issuperset({"disease_id", "gene_id", "label"})
        )


if __name__ == "__main__":
    unittest.main()
