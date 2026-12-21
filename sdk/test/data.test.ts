import assert from "node:assert/strict";
import test from "node:test";
import { groupProjections, parseReport, summarize, type EvidenceRecord } from "../src/index.js";

const header = { schema_version: 1, min_bp: 30, min_fraction: 0.5, synthetic: true };
const base = { sample: "example", transcript: "TX", transcript_status: "L", cds_bp: 80 };
const row: EvidenceRecord = {
  ...base, projection: "TX#1", projection_status: "L", chain: 1,
  query: "chr1", strand: "-", left_bp: 100, right_bp: 100, target_bp: 80,
  left_known_bp: 100, right_known_bp: 100, aligned_known_bp: 79, aligned_N_bp: 1,
  empty_gap_cds_bp: 0, masked_gap_cds_bp: 0, other_gap_cds_bp: 0, outside_bp: 0,
  gap_N_bp: 0, gap_ref_bp: 0, gap_query_bp: 0, gaps_touching_cds: 0,
  context: "QUERY_GAP", reason: "ALIGNED_N", query_start: 100, query_end: 202,
  query_N_bp: 1, ref_minus_query_bp: -2,
};

test("group alternatives once per sample and transcript, keeping raw statuses", () => {
  const records = [row, { ...row, projection: "TX#2", chain: 2, reason: "UNANCHORED",
    left_known_bp: 1, projection_status: "M" }, { ...row, sample: "other" }];
  const report = parseReport(JSON.stringify({ ...header, records }));
  const groups = groupProjections(report);
  assert.deepEqual(groups.map(g => g.records.length), [2, 1]);
  assert.equal(groups[0]?.transcript_status, "L");
  assert.equal(groups[0]?.records[1]?.projection_status, "M");
  const summary = summarize(report);
  assert.equal(summary.rows, 3);
  assert.equal(summary.samples, 2);
  assert.equal(summary.byReason.ALIGNED_N, 2);
  assert.equal(summary.unanchored, 1);
});

test("missing chains or projections retain missing counts", () => {
  const records = [
    { ...base, context: "NO_PROJECTION", reason: "NO_PROJECTION", projection: null },
    { ...base, sample: "second", reason: "UNSUPPORTED_PROJECTION", context: "UNSUPPORTED_PROJECTION",
      projection: "TX#1,2", projection_status: "M" },
    { ...base, sample: "third", reason: "CHAIN_NOT_FOUND", context: "CHAIN_NOT_FOUND",
      projection: "TX#8", chain: 8, projection_status: "M" },
  ];
  const report = parseReport({ ...header, records });
  assert.deepEqual(report.records, records);
  assert.equal(summarize(report).byReason.NO_PROJECTION, 1);
  assert.throws(() => parseReport({ ...header, records: [{ ...records[0], target_bp: 0 }] }));
});

test("reject incomplete input, invalid counts, broken partitions and unknown codes", () => {
  for (const patch of [
    { sample: " " }, { transcript_status: 0 }, { reason: "__proto__" }, { strand: "?" },
    { reason: "ALIGNED" }, { reason: "EMPTY_GAP" },
    { chain: -1 }, { query_end: 90 }, { ref_minus_query_bp: 0.5 }, { gap_N_bp: Infinity },
    { gap_query_bp: null }, { query_N_bp: 103 }, { outside_bp: 1 }, { left_known_bp: 101 },
    { aligned_known_bp: 77 }, { target_bp: 79 }, { right_bp: 2 ** 53 }, { projection: null },
  ]) {
    assert.throws(() => parseReport({ ...header, records: [{ ...row, ...patch }] }), /records\[0\]/);
  }
  for (const patch of [{ schema_version: 2 }, { synthetic: "false" }, { min_fraction: NaN },
    { min_bp: 0 }, { records: null }]) {
    assert.throws(() => parseReport({ ...header, records: [row], ...patch }));
  }
});

test("reject inconsistent transcript labels rather than choosing a preferred projection", () => {
  const records = [row, { ...row, transcript_status: "FI", projection: "TX#2", chain: 2 }];
  assert.throws(() => groupProjections(parseReport({ ...header, records })), /conflicting/);
});
