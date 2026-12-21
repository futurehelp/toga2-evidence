"""Synthetic regression for spanning gaps. Run after building TOGA2's Cython modules."""
import logging
import unittest
from unittest.mock import Mock

from cesar_preprocess import CesarPreprocessor
from modules.cesar_wrapper_constants import EXTRA_FLANK
from modules.cesar_wrapper_executables import find_gaps
from modules.preprocessing import Exon, ExonDict, intersect_exons_to_blocks
from string_splitter import transcriptwise_subchains


def map_target(width, batched, strand, start=590):
    # A 1 kb reference gap contains both target exons. Aligned DNA on each
    # side is identical across treatments. No project-specific files are used.
    size = 1000 + width
    chain = (f"chain 300000 ref 2000 + 0 2000 query {size} {strand} 0 {size} 1\n"
             f"500\t1000\t{width}\n500\n")
    group = [("target", start, 1350)]
    if batched:
        group = [("left", 100, 200), *group, ("right", 1550, 1900)]
    names, starts, ends = map(list, zip(*group))
    data, meta = transcriptwise_subchains(chain, names, starts, ends)
    exons = ExonDict()
    exons[1] = Exon(1, start, 650)
    exons[2] = Exon(2, 1200, 1350)
    return intersect_exons_to_blocks(
        exons, data["target"], "1", meta[2], meta[3], "ref", "query",
        size, meta[4], meta[7], meta[4] == meta[7], 100, 100, EXTRA_FLANK,
        logging.getLogger(__name__), False,
    )


class SpanningChainRegression(unittest.TestCase):
    def test_enclosing_gap_is_batch_invariant(self):
        for strand in "+-":
            for width in (0, 1000):
                for batched in (False, True):
                    with self.subTest(strand=strand, width=width, batched=batched):
                        mapper = map_target(width, batched, strand)
                        self.assertTrue(mapper.spanning_chain)
                        self.assertEqual((mapper.qstart, mapper.qstop), (500, 500 + width))

    def test_partially_aligned_exon_keeps_block(self):
        for strand in "+-":
            mapper = map_target(1000, True, strand, start=420)
            self.assertFalse(mapper.spanning_chain)
            self.assertTrue(any("_" not in key for key in mapper.blocks))

    def test_zero_width_does_not_launch_twobittofa(self):
        obj = Mock()
        obj._exec.return_value = ">query\n" + "N" * 1000
        extract = CesarPreprocessor.callback.extract_query_sequence
        for strand in (True, False):
            self.assertEqual(extract(obj, "query", 500, 500, strand), "")
        obj._exec.assert_not_called()
        self.assertTrue(find_gaps(extract(obj, "query", 500, 1500, True), 10))
        obj._exec.assert_called_once()


if __name__ == "__main__":
    unittest.main()
