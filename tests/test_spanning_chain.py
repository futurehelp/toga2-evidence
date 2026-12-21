"""Synthetic regression for spanning gaps. Run after building TOGA2's Cython modules."""
import unittest
from collections import defaultdict
from itertools import product
from unittest.mock import Mock, patch

from cesar_preprocess import CesarPreprocessor
from modules.cesar_wrapper_constants import MAX_CHAIN_GAP_SIZE
from modules.preprocessing import AnnotationEntry, Exon, ExonDict, find_gaps
from modules.shared import reverse_complement


def prepare_projection(width, batched, strand, start=590, disable=False):
    # A 1 kb reference gap contains both target exons. Aligned DNA on each
    # side is identical across treatments. No project-specific files are used.
    size = 1000 + width
    chain = (f"chain 300000 ref 2000 + 0 2000 query {size} {strand} 0 {size} 1\n"
             f"500\t1000\t{width}\n500\n")
    group = [("target", start, 1350)]
    if batched:
        group = [("left", 100, 200), *group, ("right", 1550, 1900)]
    # Bypass the CLI and file setup. Use the production splitter and mapper.
    cls = CesarPreprocessor.callback
    obj = cls.__new__(cls)
    obj.chains = ("1",)
    obj.chain_file = None
    obj.annot_entries = {}
    for name, left, right in group:
        exons = ExonDict({1: Exon(1, left, right)})
        if name == "target":
            exons = ExonDict({1: Exon(1, start, 650), 2: Exon(2, 1200, 1350)})
        obj.annot_entries[name] = AnnotationEntry(
            name, "ref", left, right, True, len(exons), exons
        )
    obj.query_chrom_sizes = {"query": size}
    obj.exon_locus_flank = 100
    obj.logger = Mock()
    obj.v = False
    obj.disable_spanning_chains = disable
    obj.assembly_gap_size = 10
    obj.spanning_chains = []
    obj.rejected_transcripts = []
    obj.chainmappers = defaultdict(dict)
    obj.chain2coords = {}
    with patch("cesar_preprocess.get_chain", return_value=chain):
        obj.get_chain_mappers()
    return obj


def map_target(width, batched, strand, start=590):
    return prepare_projection(width, batched, strand, start).chainmappers["target"]["1"]


def group_target(obj):
    # The neighboring transcripts only affect subchain selection.
    obj.transcripts = ("target",)
    obj.fragmented = False
    obj.spliceai_dir = None
    obj.groups = defaultdict(dict)
    obj.segments = defaultdict(dict)
    obj.universally_missing = defaultdict(dict)
    obj.copy2groups = defaultdict(lambda: defaultdict(set))
    obj.copy2proj = defaultdict(lambda: defaultdict(dict))
    obj.generate_projection_groups()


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

    def test_unplaceable_exons_still_check_query_for_gaps(self):
        # One base below the smaller exon length or above the placement limit.
        flags = (False, True)
        cases = product((59, MAX_CHAIN_GAP_SIZE + 1), "+-", flags, flags, "NA")
        for width, strand, batched, disable, base in cases:
            def read(chrom, left, right, forward):
                self.assertEqual((chrom, forward), ("query", strand == "+"))
                self.assertTrue(500 <= left < right <= 500 + width)
                self.assertLessEqual(right - left, MAX_CHAIN_GAP_SIZE)
                return base * (right - left)

            with self.subTest(
                width=width, strand=strand, batched=batched, disable=disable, base=base
            ), patch.object(CesarPreprocessor.callback, "extract_query_sequence", side_effect=read):
                obj = prepare_projection(width, batched, strand, disable=disable)
                if not disable:
                    mapper = obj.chainmappers["target"]["1"]
                    self.assertEqual(mapper.missing, {1, 2})
                    self.assertFalse(mapper.gap_located)
                    self.assertEqual((mapper.qstart, mapper.qstop), (500, 500 + width))
                    group_target(obj)
                reason = "SPANNING" if disable else "NO_EXONS_ALIGNED"
                status = "M" if base == "N" else "L"
                self.assertEqual(len(obj.rejected_transcripts), 1)
                self.assertEqual(obj.rejected_transcripts[0].split("\t")[-2:], [reason, status])

    def test_one_exon_can_still_be_placed(self):
        mapper = map_target(60, True, "+")
        self.assertFalse(mapper.spanning_chain)
        self.assertEqual(mapper.gap_located, {1})
        self.assertEqual(mapper.missing, {2})

    def test_unknown_run_across_window_boundary(self):
        # A run crosses one boundary or includes a whole intervening window.
        for strand, count, extra in product("+-", (9, 10), (0, MAX_CHAIN_GAP_SIZE)):
            seq = "A" * (MAX_CHAIN_GAP_SIZE - 5) + "nNnNn" + "N" * (count - 5 + extra) + "A"

            def read(chrom, left, right, forward):
                part = seq[left - 500:right - 500]
                return part if forward else reverse_complement(part)

            with self.subTest(strand=strand, count=count, extra=extra), patch.object(
                CesarPreprocessor.callback, "extract_query_sequence", side_effect=read
            ):
                obj = prepare_projection(len(seq), True, strand)
                obj.assembly_gap_size = 10 + extra
                group_target(obj)
                expected = "M" if count == 10 else "L"
                self.assertEqual(obj.rejected_transcripts[0].split("\t")[-1], expected)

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
