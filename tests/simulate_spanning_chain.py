"""Seeded stress test for TOGA2 subchain extraction and gap handling.

Run with the built TOGA2 src/python and src/python/modules on PYTHONPATH.
No genome, study results or external services are required.
"""
import argparse
import json
import logging
import random
from collections import Counter

from cesar_preprocess import CesarPreprocessor
from modules.cesar_wrapper_constants import EXTRA_FLANK
from modules.cesar_wrapper_executables import find_gaps
from modules.preprocessing import Exon, ExonDict, intersect_exons_to_blocks
from string_splitter import transcriptwise_subchains


class Extractor:
    """Emulate an extractor that returns unrelated Ns when given equal limits."""

    twobit2fa_binary = "twoBitToFa"
    query = "synthetic.2bit"

    def __init__(self, n):
        self.n = n
        self.calls = 0

    def _exec(self, command, message):
        self.calls += 1
        return ">synthetic\n" + ("N" * self.n if self.n else "A" * 50 + "N" * 20)


def simulate(n, seed):
    rng = random.Random(seed)
    counts = Counter()
    logger = logging.getLogger("test")
    logger.setLevel(logging.ERROR)
    for _ in range(n):
        left = rng.randint(300, 3000)
        gap = rng.randint(500, 15000)
        right = rng.randint(300, 3000)
        size = left + gap + right
        start = left + rng.randint(1, 60)
        end = left + gap - rng.randint(1, 60)
        for strand in ("+", "-"):
            for width in (0, gap):
                qsize = left + width + right
                chain = (f"chain 300000 ref {size} + 0 {size} query {qsize} {strand} 0 {qsize} 1\n"
                         f"{left}\t{gap}\t{width}\n{right}\n")
                group = [("target", start, end)]
                for batch in ("solo", "grouped"):
                    if batch == "grouped":
                        group = [("left", 10, 220), *group, ("right", size - 220, size - 10)]
                    data, m = transcriptwise_subchains(chain, *map(list, zip(*group)))
                    exons = ExonDict()
                    exons[1] = Exon(1, start, start + 105)
                    exons[2] = Exon(2, end - 150, end)
                    mapper = intersect_exons_to_blocks(
                        exons, data["target"], "1", m[2], m[3], "ref", "query",
                        qsize, m[4], m[7], m[4] == m[7], 100, 100, EXTRA_FLANK, logger, False,
                    )
                    counts["cases"] += 1
                    if not mapper.spanning_chain:
                        counts["missed_spanning_chain"] += 1
                        continue
                    origin = left if strand == "+" else right
                    if (mapper.qstart, mapper.qstop) != (origin, origin + width):
                        counts["interval_mismatch"] += 1
                        continue
                    obj = Extractor(width)
                    seq = CesarPreprocessor.callback.extract_query_sequence(
                        obj, "query", mapper.qstart, mapper.qstop, strand == "+"
                    )
                    if not width and obj.calls:
                        counts["unneeded_extraction"] += 1
                    if find_gaps(seq, 10) != bool(width):
                        counts["gap_mismatch"] += 1
                    else:
                        counts["expected"] += 1
    return counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=229)
    parser.add_argument("--layouts", type=int, default=500)
    args = parser.parse_args()
    if args.layouts < 1:
        parser.error("A positive number of layouts is required")
    results = simulate(args.layouts, args.seed)
    print(json.dumps(dict(seed=args.seed, layouts=args.layouts, **results), sort_keys=True))
    if results["expected"] != results["cases"] or results["unneeded_extraction"]:
        raise SystemExit(1)
