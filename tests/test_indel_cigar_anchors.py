import unittest

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples" / "seq2neo" / "scripts"))
from indel_cigar_anchors import query_bounds


class QueryBoundsTest(unittest.TestCase):
    def test_insertion_inside_window_is_retained(self):
        cigar = [(0, 5), (1, 2), (0, 5)]
        # M ref 100-104, I (query only), M ref 105-109
        self.assertEqual(query_bounds(cigar, 100, 100, 110), (0, 12))

    def test_insertion_between_anchors_is_retained(self):
        cigar = [(0, 3), (1, 2), (0, 2)]
        left, right = query_bounds(cigar, 100, 100, 104)
        self.assertEqual((left, right), (0, 6))
        self.assertEqual(right - left, 6)  # 4 reference bases plus the insertion

    def test_insertion_before_first_anchor_is_excluded(self):
        cigar = [(1, 2), (0, 4)]
        self.assertEqual(query_bounds(cigar, 100, 100, 104), (2, 6))

    def test_deletion_between_anchors_is_removed(self):
        cigar = [(0, 3), (2, 2), (0, 5)]
        # M ref 100-102, D ref 103-104, M ref 105-109
        self.assertEqual(query_bounds(cigar, 100, 100, 110), (0, 8))

    def test_anchor_inside_deletion_is_missing(self):
        cigar = [(0, 3), (2, 2), (0, 5)]
        self.assertIsNone(query_bounds(cigar, 100, 103, 105))
        self.assertIsNone(query_bounds(cigar, 100, 103, 106))
        self.assertIsNone(query_bounds(cigar, 100, 104, 105))

    def test_exact_edges(self):
        cigar = [(0, 10)]
        self.assertEqual(query_bounds(cigar, 100, 100, 110), (0, 10))
        self.assertEqual(query_bounds(cigar, 100, 100, 101 + 1), (0, 2))
        self.assertEqual(query_bounds(cigar, 100, 108, 110), (8, 10))
        # a one-base window yields a single query base and is rejected
        self.assertIsNone(query_bounds(cigar, 100, 109, 110))

    def test_anchor_on_match_boundary_is_mapped(self):
        cigar = [(0, 3), (2, 1), (0, 3)]
        # deletion occupies ref 103 only
        self.assertEqual(query_bounds(cigar, 100, 100, 103), (0, 3))
        self.assertEqual(query_bounds(cigar, 100, 104, 107), (3, 6))

    def test_single_base_window_is_rejected(self):
        cigar = [(0, 10)]
        self.assertIsNone(query_bounds(cigar, 100, 100, 101))
        self.assertIsNone(query_bounds(cigar, 100, 105, 106))

    def test_hard_clip_consumes_nothing(self):
        cigar = [(5, 4), (0, 5), (5, 4)]
        self.assertEqual(query_bounds(cigar, 100, 100, 105), (0, 5))

    def test_soft_clip_consumes_query_only(self):
        cigar = [(4, 3), (0, 5), (4, 2)]
        self.assertEqual(query_bounds(cigar, 100, 100, 105), (3, 8))

    def test_pad_consumes_nothing(self):
        cigar = [(6, 2), (0, 5), (6, 1)]
        self.assertEqual(query_bounds(cigar, 100, 100, 105), (0, 5))

    def test_skipped_region_inside_window_is_rejected(self):
        cigar = [(0, 5), (3, 10), (0, 5)]
        self.assertIsNone(query_bounds(cigar, 100, 100, 120))
        self.assertIsNone(query_bounds(cigar, 100, 103, 108))
        # window entirely before the skip is fine
        self.assertEqual(query_bounds(cigar, 100, 100, 105), (0, 5))
        # window entirely after the skip is fine
        self.assertEqual(query_bounds(cigar, 100, 115, 120), (5, 10))

    def test_missing_anchor_outside_alignment(self):
        cigar = [(0, 5)]
        self.assertIsNone(query_bounds(cigar, 100, 105, 110))
        self.assertIsNone(query_bounds(cigar, 100, 90, 95))

    def test_invalid_interval(self):
        cigar = [(0, 10)]
        self.assertIsNone(query_bounds(cigar, 100, 100, 100))
        self.assertIsNone(query_bounds(cigar, 100, 105, 100))
        self.assertIsNone(query_bounds(cigar, 100, -1, 5))

    def test_unknown_opcode_rejected(self):
        with self.assertRaises(ValueError):
            query_bounds([(0, 5), (9, 3)], 100, 100, 105)

    def test_sliced_query_matches_expectation(self):
        cigar = [(0, 3), (1, 2), (0, 2), (2, 1), (0, 2)]
        read = "AAA" + "II" + "BB" + "CC"
        left, right = query_bounds(cigar, 100, 100, 107)
        # 7 reference anchors -> 7 mapped bases plus the kept insertion
        self.assertEqual((left, right), (0, 8))
        self.assertEqual(read[left:right], "AAAIIBBC")


if __name__ == "__main__":
    unittest.main()
