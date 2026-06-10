import unittest

from scripts.make_splits import (
    Edge,
    make_cold_disease_split,
    make_cold_gene_split,
    make_random_edge_split,
    make_temporal_split,
)


class SplitGenerationTests(unittest.TestCase):
    def setUp(self):
        self.edges = [
            Edge("D1", "G1", 2020),
            Edge("D1", "G2", 2021),
            Edge("D2", "G2", 2022),
            Edge("D2", "G3", 2023),
            Edge("D3", "G1", 2024),
            Edge("D3", "G4", 2025),
        ]

    def test_random_edge_split_partitions_all_edges(self):
        split = make_random_edge_split(self.edges, seed=7, train_frac=0.5, valid_frac=0.25)
        all_split_edges = split.train + split.valid + split.test

        self.assertCountEqual(all_split_edges, self.edges)
        self.assertEqual(len(all_split_edges), len(set(all_split_edges)))
        self.assertGreater(len(split.train), 0)
        self.assertGreater(len(split.test), 0)

    def test_cold_disease_split_removes_test_diseases_from_train_and_valid(self):
        split = make_cold_disease_split(self.edges, seed=3, test_frac=0.34, valid_frac=0.34)
        train_valid_diseases = {edge.disease_id for edge in split.train + split.valid}
        test_diseases = {edge.disease_id for edge in split.test}

        self.assertTrue(test_diseases)
        self.assertTrue(train_valid_diseases.isdisjoint(test_diseases))

    def test_cold_gene_split_removes_test_genes_from_train_and_valid(self):
        split = make_cold_gene_split(self.edges, seed=5, test_frac=0.25, valid_frac=0.25)
        train_valid_genes = {edge.gene_id for edge in split.train + split.valid}
        test_genes = {edge.gene_id for edge in split.test}

        self.assertTrue(test_genes)
        self.assertTrue(train_valid_genes.isdisjoint(test_genes))

    def test_temporal_split_uses_cutoff_year_without_future_leakage(self):
        split = make_temporal_split(self.edges, cutoff_year=2022, valid_year=2021)

        self.assertTrue(all(edge.first_seen_year <= 2021 for edge in split.train))
        self.assertTrue(all(edge.first_seen_year == 2022 for edge in split.valid))
        self.assertTrue(all(edge.first_seen_year > 2022 for edge in split.test))


if __name__ == "__main__":
    unittest.main()
