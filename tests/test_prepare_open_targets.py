import unittest

import pandas as pd

from scripts.prepare_open_targets_edges import normalize_association_frame


class PrepareOpenTargetsTests(unittest.TestCase):
    def test_normalize_association_frame_accepts_new_schema(self):
        raw = pd.DataFrame(
            [
                {"diseaseId": "EFO_1", "targetId": "ENSG1", "score": 0.7},
                {"diseaseId": "EFO_1", "targetId": "ENSG1", "score": 0.5},
            ]
        )

        out = normalize_association_frame(raw, release="26.03")

        self.assertEqual(out.to_dict("records"), [{"disease_id": "EFO_1", "gene_id": "ENSG1", "score": 0.7, "release": "26.03"}])

    def test_normalize_association_frame_accepts_snake_case_schema(self):
        raw = pd.DataFrame(
            [
                {"disease_id": "EFO_2", "target_id": "ENSG2", "overall_score": 0.2},
            ]
        )

        out = normalize_association_frame(raw, release="25.09")

        self.assertEqual(out.to_dict("records"), [{"disease_id": "EFO_2", "gene_id": "ENSG2", "score": 0.2, "release": "25.09"}])

    def test_normalize_association_frame_accepts_2603_association_score(self):
        raw = pd.DataFrame(
            [
                {
                    "diseaseId": "EFO_3",
                    "targetId": "ENSG3",
                    "associationScore": 0.9,
                    "timeseries": [{"year": 2026}],
                },
            ]
        )

        out = normalize_association_frame(raw, release="26.03")

        self.assertEqual(out.to_dict("records"), [{"disease_id": "EFO_3", "gene_id": "ENSG3", "score": 0.9, "release": "26.03"}])


if __name__ == "__main__":
    unittest.main()
