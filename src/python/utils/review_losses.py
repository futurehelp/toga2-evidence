#!/usr/bin/env python3
"""Review TOGA2 projections against coding bases, chain gaps and query Ns."""
from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from bisect import bisect_right
from pathlib import Path

from audit_loss_context import Chain, Feature, audit, features, inspect_chain, read_calls

CATEGORIES = ("aligned_known_bp", "aligned_N_bp", "empty_gap_cds_bp",
              "masked_gap_cds_bp", "other_gap_cds_bp", "outside_bp")
COLUMNS = ("sample", "summary", "bed", "chain", "query_2bit", "left", "target", "right")


class Mask:
    """Prefix sums for disjoint forward-query intervals. Never fetch sequence."""

    def __init__(self, size, blocks):
        self.size = size
        self.starts, self.ends, self.totals = [], [], [0]
        last = 0
        for a, b in blocks:
            if not last <= a < b <= size:
                raise ValueError("Expected sorted, disjoint N intervals inside the query")
            self.starts.append(a)
            self.ends.append(b)
            self.totals.append(self.totals[-1] + b - a)
            last = b

    def before(self, pos):
        i = bisect_right(self.ends, pos)
        partial = max(0, pos - self.starts[i]) if i < len(self.starts) else 0
        return self.totals[i] + partial

    def count(self, lo, hi, strand):
        if not 0 <= lo <= hi <= self.size:
            raise ValueError("Invalid query interval")
        if strand == "-":
            lo, hi = self.size - hi, self.size - lo
        return self.before(hi) - self.before(lo)


def partition(feature: Feature, chain: Chain, mask: Mask) -> dict:
    """Partition reference coding bases. Unaligned gaps have no basewise map.

    Count a query gap once even if its reference span includes multiple exons.
    No interpolation through a replacement, even for equal-length spans.
    """
    counts = dict.fromkeys(CATEGORIES, 0)
    counts.update(gaps_touching_cds=0, gap_N_bp=0, gap_query_bp=0, gap_ref_bp=0)
    exons = feature.exons
    i = 0

    def overlaps(start, stop):
        nonlocal i
        while i < len(exons) and exons[i][1] <= start:
            i += 1
        j = i
        while j < len(exons) and exons[j][0] < stop:
            a, b = exons[j]
            yield max(a, start), min(b, stop)
            j += 1

    prev_t = prev_q = None
    for t, q, size in chain.blocks:
        if prev_t is not None and t > prev_t:
            n = sum(b - a for a, b in overlaps(prev_t, t))
            if n:
                masked = mask.count(prev_q, q, chain.strand)
                counts["gaps_touching_cds"] += 1
                counts["gap_N_bp"] += masked
                counts["gap_query_bp"] += q - prev_q
                counts["gap_ref_bp"] += t - prev_t
                if q == prev_q:
                    key = "empty_gap_cds_bp"
                elif masked:
                    key = "masked_gap_cds_bp"
                else:
                    key = "other_gap_cds_bp"
                counts[key] += n
        for a, b in overlaps(t, t + size):
            unknown = mask.count(q + a - t, q + b - t, chain.strand)
            counts["aligned_N_bp"] += unknown
            counts["aligned_known_bp"] += b - a - unknown
        prev_t, prev_q = t + size, q + size
        if prev_t >= exons[-1][1]:
            break
    counts["outside_bp"] = feature.length - sum(counts[k] for k in CATEGORIES[:-1])
    if counts["outside_bp"] < 0:
        raise ValueError("Overlapping chain coverage")
    return counts


def explain(trio, chain, gaps, fraction=0.5, min_bp=30):
    """Keep the original interval context separate from the CDS-specific review."""
    row = inspect_chain(trio, chain, gaps, fraction, min_bp)
    mask = Mask(chain.size, gaps)
    left, target, right = (partition(f, chain, mask) for f in trio)
    if row["target_bp"] != target["aligned_N_bp"] + target["aligned_known_bp"]:
        raise ValueError("Inconsistent aligned coding counts")
    row.update(target, left_known_bp=left["aligned_known_bp"],
               right_known_bp=right["aligned_known_bp"])
    if any(part["aligned_known_bp"] < max(min_bp, fraction * flank.length)
           for flank, part in ((trio[0], left), (trio[2], right))):
        return dict(row, reason="UNANCHORED")
    if target["outside_bp"]:
        raise ValueError("Bracketing anchors cannot leave coding bases outside the chain")
    flags = [tag for key, tag in (("aligned_N_bp", "ALIGNED_N"),
                                 ("empty_gap_cds_bp", "EMPTY_GAP"),
                                 ("masked_gap_cds_bp", "MASKED_GAP"),
                                 ("other_gap_cds_bp", "OTHER_GAP")) if target[key]]
    reason = "MIXED" if len(flags) > 1 else (flags[0] if flags else "ALIGNED")
    return dict(row, reason=reason)


def records(sample, target, status, trio, chain_file, query, calls, fraction=0.5, min_bp=30):
    for row in audit(trio, chain_file, query, calls, fraction, min_bp, inspector=explain):
        row.setdefault("reason", row["context"])
        yield dict(row, sample=sample, transcript=target,
                   transcript_status=status, cds_bp=trio[1].length)


def run_manifest(path, fraction, min_bp):
    """Each row specifies a locus and a matched set of inputs for one query."""
    import py2bit

    seen = set()
    with path.open(encoding="utf-8-sig", newline="") as stream:
        table = csv.DictReader(stream, delimiter="\t")
        if table.fieldnames != list(COLUMNS):
            raise ValueError("Expected TSV header: " + "\t".join(COLUMNS))
        for row in table:
            if None in row or not all(item and item.strip() for item in row.values()):
                raise ValueError(f"Invalid fields on line {table.line_num}")
            key = row["sample"], row["target"]
            if key in seen:
                raise ValueError(f"Duplicate sample and target on line {table.line_num}")
            seen.add(key)
            paths = {k: path.parent / row[k] for k in COLUMNS[1:5]}
            names = [row[k] for k in ("left", "target", "right")]
            with paths["bed"].open() as handle:
                trio = features(handle, names)
            with paths["summary"].open() as handle:
                status, calls = read_calls(handle, row["target"])
            opener = gzip.open if paths["chain"].suffix == ".gz" else open
            with opener(paths["chain"], "rt") as handle, py2bit.open(str(paths["query_2bit"])) as query:
                yield from records(*key, status, trio, handle, query, calls, fraction, min_bp)
        if not seen:
            raise ValueError("Manifest is empty")


class DemoAssembly:
    """Minimal py2bit interface for the synthetic example."""

    def __init__(self, size, intervals):
        self.size, self.intervals = size, intervals

    def chroms(self):
        return {"query": self.size}

    def hardMaskedBlocks(self, chrom):
        return self.intervals


def demo():
    """Designed examples with illustrative input labels, never a TOGA2 benchmark."""
    trio = [Feature("ref", ((0, 100),)), Feature("ref", ((100, 140), (160, 200))),
            Feature("ref", ((200, 300),))]
    cases = (
        ("Intervening intronic Ns", "FI", "+", 300, "300", [(140, 160)]),
        ("Single aligned N", "FI", "-", 300, "300", [(119, 120)]),
        ("Unknown replacement", "M", "+", 300, "100 100 100\n100", [(100, 200)]),
        ("Empty query interval", "L", "+", 200, "100 100 0\n100", []),
        ("Unaligned replacement", "UL", "+", 255, "100 100 55\n100", []),
        ("Left flank unresolved", "L", "+", 300, "300", [(0, 96)]),
    )
    for name, status, strand, size, blocks, intervals in cases:
        chain = f"chain 1 ref 300 + 0 300 query {size} {strand} 0 {size} 1\n{blocks}\n"
        yield from records("Demo · " + name, "TARGET", status, trio, chain.splitlines(),
                           DemoAssembly(size, intervals), {"TARGET#1": (1, status)})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument("--manifest", type=Path, help="one row per sample and target (TSV)")
    source.add_argument("--demo", action="store_true", help="show six synthetic examples")
    parser.add_argument("--html", type=Path, help="also write an offline report to a new file")
    parser.add_argument("--min-fraction", type=float, default=0.5)
    parser.add_argument("--min-bp", type=int, default=30)
    args = parser.parse_args()
    if not 0 < args.min_fraction <= 1 or args.min_bp < 1:
        parser.error("Require 0 < min-fraction <= 1 and min-bp >= 1")
    if args.demo and (args.min_fraction, args.min_bp) != (0.5, 30):
        parser.error("The demo uses fixed thresholds. Use a manifest for custom thresholds.")
    try:
        rows = list(demo() if args.demo else run_manifest(
            args.manifest, args.min_fraction, args.min_bp))
        if args.html:
            from evidence_html import render
            document = render(rows, synthetic=args.demo, min_bp=args.min_bp, fraction=args.min_fraction)
            with args.html.open("x", encoding="utf-8") as handle:
                handle.write(document)
        json.dump(dict(schema_version=1, synthetic=args.demo, min_bp=args.min_bp,
                       min_fraction=args.min_fraction, records=rows), sys.stdout, indent=2)
        print()
    except ImportError as exc:
        parser.error(f"Check dependencies (py2bit for real queries): {exc}")
    except (OSError, RuntimeError, ValueError, csv.Error) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
