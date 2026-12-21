"""Review partitions against a per-base oracle and an end-to-end toy 2bit file."""
import gzip
import importlib.util
import json
from pathlib import Path
import random
import struct
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

UTILS = Path(__file__).resolve().parents[1] / "src/python/utils"
sys.path.insert(0, str(UTILS))
from audit_loss_context import Chain, Feature
from evidence_html import render
from review_losses import CATEGORIES, COLUMNS, Mask, demo, partition, records


class EvidenceTests(unittest.TestCase):
    def test_demo_and_untrusted_names(self):
        rows = list(demo())
        self.assertEqual([r["reason"] for r in rows], [
            "ALIGNED", "ALIGNED_N", "MASKED_GAP", "EMPTY_GAP", "OTHER_GAP", "UNANCHORED"])
        self.assertEqual((rows[0]["query_N_bp"], rows[0]["gap_N_bp"]), (20, 0))
        self.assertEqual(rows[1]["aligned_N_bp"], 1)
        self.assertEqual(rows[2]["masked_gap_cds_bp"], 80)
        self.assertEqual(rows[2]["gap_N_bp"], 100)
        self.assertEqual(rows[-1]["left_known_bp"], 4)
        rows[0]["sample"] = "<script>alert(1)</script>"
        html = render(rows, synthetic=True)
        self.assertNotIn("<script", html)
        self.assertIn("&lt;script&gt;", html)
        self.assertIn("Synthetic", html)

    def test_incomplete_and_fragmented_projections(self):
        from review_losses import DemoAssembly
        inputs = ("s", "tx", "L", [Feature("r", ((a, a + 10),)) for a in (0, 10, 20)],
                  [], DemoAssembly(30, []))
        rows = list(records(*inputs, {"tx#7": (7, "L"), "tx#8,9": (None, "M")}))
        self.assertEqual([r["reason"] for r in rows], ["CHAIN_NOT_FOUND", "UNSUPPORTED_PROJECTION"])
        self.assertEqual(next(records(*inputs, {}))["reason"], "NO_PROJECTION")
        self.assertTrue(all("target_bp" not in r for r in rows))

    def test_disallow_overlapping_masks(self):
        for intervals in ([(0, 3), (2, 4)], [(-2, 3)], [(2, 101)], [(5, 5)]):
            with self.assertRaises(ValueError):
                Mask(100, intervals)

    def test_seeded_per_base_oracle(self):
        # Build the expected category for each position *before* intersecting
        # exons. A two-pointer implementation must agree on both strands.
        rng = random.Random(7301)
        feature = Feature("ref", ((3, 9), (11, 15), (17, 32), (37, 40)))
        for _ in range(1000):
            t, q = rng.randrange(12), rng.randrange(8)
            blocks = []
            for _ in range(rng.randint(1, 10)):
                span = rng.randint(1, 6)
                blocks.append((t, q, span))
                t += span + rng.randrange(9)
                q += span + rng.randrange(7)
            size = q + 8
            unknown = set(rng.sample(range(size), rng.randint(0, size)))
            mask = Mask(size, [(x, x + 1) for x in sorted(unknown)])
            for strand in "+-":
                chain = Chain(1, "q", size, strand, tuple(blocks))
                masked = unknown if strand == "+" else {size - 1 - x for x in unknown}
                truth = {}
                for start, pos, span in blocks:
                    for j in range(span):
                        truth[start + j] = "aligned_N_bp" if pos + j in masked else "aligned_known_bp"
                for (a, b, length), (x, y, _) in zip(blocks, blocks[1:]):
                    interval = set(range(b + length, y))
                    tag = ("empty_gap_cds_bp" if not interval else
                           "masked_gap_cds_bp" if interval & masked else "other_gap_cds_bp")
                    for pos in range(a + length, x):
                        truth[pos] = tag
                expected = dict.fromkeys(CATEGORIES, 0)
                for a, b in feature.exons:
                    for pos in range(a, b):
                        expected[truth.get(pos, "outside_bp")] += 1
                got = partition(feature, chain, mask)
                self.assertEqual({k: got[k] for k in expected}, expected)

    @unittest.skipUnless(importlib.util.find_spec("py2bit"), "optional py2bit is absent")
    def test_manifest_cli(self):
        # Single 300-base chromosome with [120,125) masked. Input is synthetic.
        with TemporaryDirectory() as work:
            base = Path(work)
            (base / "query.2bit").write_bytes(
                struct.pack("=4I", 0x1A412743, 0, 1, 0) + b"\x01q" + struct.pack("=I", 22)
                + struct.pack("=6I", 300, 1, 120, 5, 0, 0) + bytes(75))
            (base / "a.bed").write_text("".join(
                f"r\t{i}\t{i+100}\t{name}\t0\t+\t{i}\t{i+100}\t0\t1\t100,\t0,\n"
                for i, name in zip((0, 100, 200), "LTR")))
            (base / "calls").write_text("level\tentry\tstatus\nTRANSCRIPT\tT\tI\nPROJECTION\tT#1\tI\n")
            with gzip.open(base / "a.chain.gz", "wt") as fh:
                fh.write("chain 5 r 300 + 0 300 q 300 + 0 300 1\n300\n")
            manifest = base / "manifest.tsv"
            entry = "run\tcalls\ta.bed\ta.chain.gz\tquery.2bit\tL\tT\tR\n"
            manifest.write_text("\t".join(COLUMNS) + "\n" + entry)
            args = [sys.executable, UTILS / "review_losses.py", "--manifest", manifest]
            data = json.loads(subprocess.check_output(args))
            self.assertFalse(data["synthetic"])
            self.assertEqual(data["records"][0]["aligned_N_bp"], 5)
            with manifest.open("a") as f:
                f.write(entry)
            failed = subprocess.run(args, capture_output=True)
            self.assertNotEqual(failed.returncode, 0)
            self.assertIn(b"Duplicate sample", failed.stderr)
            self.assertEqual(failed.stdout, b"")


if __name__ == "__main__":
    unittest.main()
