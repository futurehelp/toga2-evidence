#!/usr/bin/env python3
"""Deterministic coordinate tests for the audit. These do not execute TOGA2."""
import argparse
import io
import random
import unittest
from collections import Counter
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src/python/utils"))
from audit_loss_context import Feature, audit, chains, features, read_calls  # noqa: E402


class Query:
    def __init__(self, size, gaps):
        self.size, self.gaps = size, gaps

    def chroms(self):
        return {"q": self.size}

    def hardMaskedBlocks(self, name):
        assert name == "q"
        return self.gaps


CASES = {
    "removed": "CHECK_SEQUENCE",
    "unknown": "QUERY_GAP",
    "intact": "CHECK_SEQUENCE",
    "unchanged_span": "NO_CDS_NO_CONTRACTION",
    "weak_left": "UNANCHORED",
    "weak_right": "UNANCHORED",
    "gap_one_base": "QUERY_GAP",
    "adjacent_outside": "CHECK_SEQUENCE",
    "partial_removal": "CHECK_SEQUENCE",
    "insertion_with_gap": "QUERY_GAP",
}


def example(rng, kind, strand):
    """Construct the truth on the forward query axis first, then encode the chain."""
    a = rng.randint(60, 400)
    left, right = rng.randint(80, 500), rng.randint(80, 500)
    mid = rng.randint(50, 10000)
    width = mid
    if kind == "removed":
        width = 0
    if kind == "partial_removal":
        width = rng.randrange(1, mid)
    if kind == "insertion_with_gap":
        width += rng.randint(1, 300)
    rlo, rhi = a + left, a + left + mid
    rsize = rhi + right + 50
    trio = [Feature("r", ((a, rlo),)), Feature("r", ((rlo, rhi),)),
            Feature("r", ((rhi, rhi + right),))]
    qlo = rng.randint(600, 1800)
    qhi = qlo + width
    qsize = qhi + rng.randint(700, 2400)
    first, last = left, right
    if kind == "weak_left":
        first = left // 3
    if kind == "weak_right":
        last = right // 3
    start = qlo - first if strand == "+" else qsize - qhi - first
    gaps = []
    if kind in ("unknown", "insertion_with_gap"):
        gaps = [(qlo, qhi)]
    if kind == "gap_one_base":
        p = rng.randrange(qlo, qhi)
        gaps = [(p, p + 1)]
    if kind == "adjacent_outside":
        gaps = [(qlo - 3, qlo), (qhi, qhi + 4)]
    text = (f"chain 50000 r {rsize} + {rlo-first} {rhi+last} q {qsize} {strand} "
            f"{start} {start+first+width+last} 7\n")
    covered = 0
    if kind in ("intact", "adjacent_outside"):
        text += f"{first+mid+last}\n"
        covered = mid
    elif kind == "partial_removal":
        text += f"{first+width} {mid-width} 0\n{last}\n"
        covered = width
    else:
        text += f"{first} {mid} {width}\n{last}\n"
    row, = audit(trio, io.StringIO(text), Query(qsize, gaps), {"tx#7": (7, "L")})
    if row["context"] != CASES[kind] or row["target_bp"] != covered:
        raise AssertionError((kind, strand, row))
    if row["context"] != "UNANCHORED":
        expected_n = {"unknown": width, "gap_one_base": 1, "insertion_with_gap": width}.get(kind, 0)
        actual = tuple(row[k] for k in ("query_start", "query_end", "ref_minus_query_bp", "query_N_bp"))
        if actual != (qlo, qhi, mid - width, expected_n):
            raise AssertionError((kind, strand, row))
    return row


class TestContext(unittest.TestCase):
    def test_matched_pair(self):
        a = example(random.Random(42), "unknown", "-")
        b = example(random.Random(42), "removed", "-")
        self.assertEqual(a["projection_status"], b["projection_status"])
        self.assertEqual(a["query_N_bp"], b["ref_minus_query_bp"])
        self.assertNotEqual(a["context"], b["context"])

    def test_bed_clips_utrs_and_keeps_introns_out(self):
        bed = ("r\t0\t100\tleft\t0\t-\t0\t100\t0\t1\t100,\t0,\n"
               "r\t100\t300\tgene\t0\t-\t120\t270\t0\t2\t50,100,\t0,100,\n"
               "r\t300\t400\tright\t0\t+\t300\t400\t0\t1\t100\t0\n")
        trio = features(bed.splitlines(), ["left", "gene", "right"])
        text = "chain 20000 r 400 + 0 400 q 400 + 0 400 4\n400\n"
        row, = audit(trio, text.splitlines(), Query(400, []), {"gene#4": (4, "FI")})
        self.assertEqual(row["target_bp"], 100)
        with self.assertRaises(ValueError):
            features(bed.splitlines(), ["right", "gene", "left"])

    def test_missing_chain_and_empty_projection(self):
        trio = [Feature("r", ((i, i + 60),)) for i in (0, 100, 200)]
        for calls, expected in [({"t#4": (4, "L")}, "CHAIN_NOT_FOUND"), ({}, "NO_PROJECTION")]:
            row, = audit(trio, [], Query(400, []), calls)
            self.assertEqual(row["context"], expected)

    def test_projection_identifiers(self):
        text = ("level\tentry\tstatus\nTRANSCRIPT\ttx#a\tL\n"
                "PROJECTION\ttx#a#3#paralog\tUL\nPROJECTION\ttx#a#4#retro\tI\n"
                "PROJECTION\ttx#a#5,6\tM\nPROJECTION\ttx#a#b#7\tL\nPROJECTION\ttx#a#9$1\tM\n")
        status, calls = read_calls(io.StringIO(text), "tx#a")
        self.assertEqual(status, "L")
        self.assertEqual(calls, {"tx#a#3#paralog": (3, "UL"), "tx#a#4#retro": (4, "I"),
                                 "tx#a#5,6": (None, "M"), "tx#a#9$1": (None, "M")})
        trio = [Feature("r", ((i, i + 60),)) for i in (0, 100, 200)]
        contexts = [r["context"] for r in audit(trio, [], Query(400, []), calls)]
        self.assertEqual(contexts.count("UNSUPPORTED_PROJECTION"), 2)

    def test_empty_or_ambiguous_summary(self):
        head = "level\tentry\tstatus\n"
        tx = "TRANSCRIPT\ttx\tL\n"
        proj = "PROJECTION\ttx#1\tL\n"
        for data in ("", proj, tx + tx, proj + proj + tx):
            with self.assertRaises(ValueError):
                read_calls(io.StringIO(head + data), "tx")

    def test_bad_chains_fail(self):
        header = "chain 20000 r 400 + 0 400 q 400 + 0 400 4\n"
        for text in (header, header + "399\n", header + "1 -2 0\n", (header + "400\n") * 2):
            with self.assertRaises(ValueError):
                list(chains(text.splitlines(), "r", {4}))
        trio = [Feature("r", ((i, i + 60),)) for i in (0, 100, 200)]
        with self.assertRaises(ValueError):
            list(audit(trio, (header + "400\n").splitlines(), Query(399, []), {"t#4": (4, "L")}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=229)
    parser.add_argument("--draws", type=int, default=1000, help="Draws per scenario per strand")
    args = parser.parse_args()
    if args.draws < 1:
        parser.error("Require at least one draw")
    suite = unittest.main(argv=[sys.argv[0]], exit=False)
    if not suite.result.wasSuccessful():
        sys.exit(1)
    rng = random.Random(args.seed)
    counts = Counter()
    for case in CASES:
        for orientation in ("+", "-"):
            for _ in range(args.draws):
                example(rng, case, orientation)
                counts[case] += 1
    print(f"{sum(counts.values())} coordinate checks passed with seed {args.seed}")
    for case, count in counts.items():
        print(case, count, CASES[case], sep="\t")
