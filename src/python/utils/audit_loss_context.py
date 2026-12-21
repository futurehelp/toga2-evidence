#!/usr/bin/env python3
"""Inspect chain evidence behind a TOGA2 transcript without changing its status."""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable

Interval = tuple[int, int]


@dataclass(frozen=True)
class Feature:
    chrom: str
    exons: tuple[Interval, ...]

    @property
    def length(self):
        return sum(b - a for a, b in self.exons)


def features(lines: Iterable[str], names: list[str]) -> list[Feature]:
    """Clip BED12 blocks to coding sequence, in genomic order on both strands."""
    if len(names) != 3 or len(set(names)) != 3:
        raise ValueError("Require distinct left, target and right transcripts")
    found = {}
    for line in lines:
        row = line.rstrip().split("\t")
        if len(row) < 4 or row[3] not in names:
            continue
        name = row[3]
        if name in found or len(row) < 12:
            raise ValueError(f"Duplicate or incomplete BED record for {name}")
        start, end, lo, hi, n = (int(row[i]) for i in (1, 2, 6, 7, 9))
        sizes, offsets = [list(map(int, v.rstrip(",").split(","))) for v in row[10:12]]
        if not (0 <= start <= lo < hi <= end and n == len(sizes) == len(offsets)):
            raise ValueError(f"Invalid coding coordinates for {name}")
        blocks = []
        prev = start
        for size, offset in zip(sizes, offsets):
            a, b = start + offset, start + offset + size
            if not prev <= a < b <= end:
                raise ValueError(f"Invalid block for {name}")
            prev = b
            if max(a, lo) < min(b, hi):
                blocks.append((max(a, lo), min(b, hi)))
        if not blocks:
            raise ValueError(f"No coding blocks for {name}")
        found[name] = Feature(row[0], tuple(blocks))
    if len(found) != 3:
        raise ValueError(f"Missing BED records: {sorted(set(names) - found.keys())}")
    trio = [found[name] for name in names]
    for left, right in zip(trio, trio[1:]):
        if left.chrom != right.chrom or left.exons[-1][1] > right.exons[0][0]:
            raise ValueError("Use nonoverlapping CDSs on one chromosome in genomic order")
    return trio


@dataclass(frozen=True)
class Chain:
    number: int
    chromosome: str
    size: int
    strand: str
    # Reference start, query start in alignment orientation, aligned length.
    blocks: tuple[tuple[int, int, int], ...]


def chains(lines: Iterable[str], chrom: str, ids: set[int]) -> Iterable[Chain]:
    """Stream selected UCSC chains. Reject ambiguous IDs and truncated alignments."""
    selected = None
    seen = set()
    for line in lines:
        if not line.strip() or line.startswith("#"):
            continue
        f = line.split()
        if f[0] == "chain":
            if selected is not None or len(f) != 13:
                raise ValueError("Truncated chain or malformed header")
            number = int(f[12])
            if number not in ids:
                continue
            if number in seen or f[2] != chrom or f[4] != "+" or f[9] not in ("+", "-"):
                raise ValueError(f"Conflicting ID, chromosome or strand on chain {number}")
            seen.add(number)
            t, te, q, qe = map(int, (f[5], f[6], f[10], f[11]))
            if not (0 <= t < te <= int(f[3]) and 0 <= q < qe <= int(f[8])):
                raise ValueError(f"Bad bounds for chain {number}")
            selected = number, f[7], int(f[8]), f[9]
            blocks = []
        elif selected is not None:
            if len(f) not in (1, 3):
                raise ValueError("Invalid chain block")
            size, *gaps = map(int, f)
            if size < 1 or any(gap < 0 for gap in gaps):
                raise ValueError("Negative gap or nonpositive block")
            blocks.append((t, q, size))
            t, q = t + size, q + size
            if gaps:
                t, q = t + gaps[0], q + gaps[1]
            else:
                if (t, q) != (te, qe):
                    raise ValueError(f"Block totals disagree for chain {number}")
                yield Chain(*selected, tuple(blocks))
                selected = None
    if selected is not None:
        raise ValueError("Incomplete final chain")


def coverage(feature: Feature, chain: Chain):
    """Return aligned CDS bases and the outermost aligned coordinates on both axes."""
    count, first, last, i = 0, None, None, 0
    for t, q, size in chain.blocks:
        while i < len(feature.exons) and feature.exons[i][1] <= t:
            i += 1
        j = i
        while j < len(feature.exons) and feature.exons[j][0] < t + size:
            a, b = feature.exons[j]
            lo, hi = max(t, a), min(t + size, b)
            count += hi - lo
            first = first or (lo, q + lo - t)
            last = hi, q + hi - t
            j += 1
    return count, first, last


def inspect_chain(trio: list[Feature], chain: Chain, gaps: Iterable[Interval],
                  fraction: float = 0.5, min_bp: int = 30) -> dict:
    """Triage only. Even an anchored contraction can represent collapsed sequence."""
    if not (0 < fraction <= 1 and min_bp >= 1):
        raise ValueError("Invalid anchor thresholds")
    left, target, right = [coverage(f, chain) for f in trio]
    result = dict(chain=chain.number, query=chain.chromosome, strand=chain.strand,
                  left_bp=left[0], target_bp=target[0], right_bp=right[0])
    if any(hit[0] < max(min_bp, fraction * gene.length)
           for hit, gene in ((left, trio[0]), (right, trio[2]))):
        return dict(result, context="UNANCHORED")
    # Use inner aligned edges. Query N intervals are in forward coordinates.
    t0, q0 = left[2]
    t1, q1 = right[1]
    if chain.strand == "-":
        q0, q1 = chain.size - q1, chain.size - q0
    if not (0 <= q0 <= q1 <= chain.size and t0 <= t1):
        raise ValueError("Inconsistent anchor order")
    missing = sum(max(0, min(q1, b) - max(q0, a)) for a, b in gaps)
    delta = (t1 - t0) - (q1 - q0)
    result.update(query_start=q0, query_end=q1, query_N_bp=missing, ref_minus_query_bp=delta)
    if missing:
        label = "QUERY_GAP"
    elif target[0] == 0 and delta <= 0:
        label = "NO_CDS_NO_CONTRACTION"
    else:
        label = "CHECK_SEQUENCE"
    return dict(result, context=label)


def read_calls(handle, target: str):
    """Parse TOGA2 loss_summary.tsv. Preserve transcript and projection statuses."""
    calls, status = {}, None
    reader = csv.DictReader(handle, delimiter="\t")
    if reader.fieldnames != ["level", "entry", "status"]:
        raise ValueError("Expected a TOGA2 loss summary with level, entry, status columns")
    for row in reader:
        entry = row["entry"]
        if not entry or not row["status"]:
            raise ValueError("Incomplete loss summary")
        if row["level"] == "TRANSCRIPT" and entry == target:
            if status is not None:
                raise ValueError("Duplicate transcript status")
            status = row["status"]
        if row["level"] == "PROJECTION":
            base, fragment, _ = entry.partition("$")
            base = base.removesuffix("#paralog").removesuffix("#retro")
            tx, separator, suffix = base.rpartition("#")
            if tx != target or not separator:
                continue
            if entry in calls:
                raise ValueError(f"Duplicate projection ID: {entry}")
            # Never collapse a fragmented projection into one arbitrarily chosen chain.
            number = int(suffix) if not fragment and suffix.isdecimal() else None
            calls[entry] = (number, row["status"])
    if not status:
        raise ValueError(f"No transcript status for {target}")
    return status, calls


def audit(trio, chain_file, query, calls, fraction=0.5, min_bp=30, *, inspector=inspect_chain):
    """Read chromosome sizes and hard-masked intervals from a py2bit handle."""
    rows = {}
    sizes, gaps = query.chroms(), {}
    ids = {number for number, _ in calls.values() if number is not None}
    for chain in chains(chain_file, trio[1].chrom, ids):
        chrom = chain.chromosome
        if sizes.get(chrom) != chain.size:
            raise ValueError(f"Wrong query assembly or chromosome length for {chrom}")
        if chrom not in gaps:
            gaps[chrom] = query.hardMaskedBlocks(chrom)
        rows[chain.number] = inspector(trio, chain, gaps[chrom], fraction, min_bp)
    for entry, (number, projection) in sorted(calls.items()):
        if number is None:
            row = dict(context="UNSUPPORTED_PROJECTION")
        else:
            row = rows.get(number, dict(chain=number, context="CHAIN_NOT_FOUND"))
        yield dict(row, projection=entry, projection_status=projection)
    if not calls:
        yield dict(context="NO_PROJECTION")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("summary", "bed", "chain", "query-2bit"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--transcripts", nargs=3, metavar=("LEFT", "TARGET", "RIGHT"), required=True)
    parser.add_argument("--min-fraction", type=float, default=0.5)
    parser.add_argument("--min-bp", type=int, default=30)
    args = parser.parse_args()
    try:
        import py2bit
    except ImportError:
        parser.error("Install py2bit to read the query genome")
    target = args.transcripts[1]
    try:
        with args.bed.open() as handle:
            trio = features(handle, args.transcripts)
        with args.summary.open() as handle:
            status, calls = read_calls(handle, target)
        opener = gzip.open if args.chain.suffix == ".gz" else open
        with opener(args.chain, "rt") as handle, py2bit.open(str(args.query_2bit)) as query:
            rows = list(audit(trio, handle, query, calls, args.min_fraction, args.min_bp))
    except (OSError, RuntimeError, ValueError) as exc:
        parser.error(str(exc))
    fields = ("transcript", "transcript_status", "projection", "chain", "projection_status", "query", "strand",
              "left_bp", "target_bp", "right_bp", "query_start", "query_end", "query_N_bp",
              "ref_minus_query_bp", "context")
    writer = csv.DictWriter(sys.stdout, fields, delimiter="\t", lineterminator="\n", restval=".")
    writer.writeheader()
    for row in rows:
        writer.writerow(dict(row, transcript=target, transcript_status=status))


if __name__ == "__main__":
    main()
