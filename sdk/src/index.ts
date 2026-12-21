/** Browser-safe reader for the version 1 TOGA2 Evidence JSON report. */
const unavailable = ["NO_PROJECTION", "UNSUPPORTED_PROJECTION", "CHAIN_NOT_FOUND"] as const;
const reasons = [...unavailable, "UNANCHORED", "ALIGNED", "ALIGNED_N", "EMPTY_GAP",
  "MASKED_GAP", "OTHER_GAP", "MIXED"] as const;
const contexts = [...unavailable, "UNANCHORED", "QUERY_GAP", "CHECK_SEQUENCE",
  "NO_CDS_NO_CONTRACTION"] as const;
const partition = ["aligned_known_bp", "aligned_N_bp", "empty_gap_cds_bp",
  "masked_gap_cds_bp", "other_gap_cds_bp", "outside_bp"] as const;
const metrics = [...partition, "left_bp", "target_bp", "right_bp", "left_known_bp",
  "right_known_bp", "gaps_touching_cds", "gap_N_bp", "gap_query_bp", "gap_ref_bp"] as const;
const coordinates = ["query_start", "query_end", "query_N_bp", "ref_minus_query_bp"] as const;

export type ReviewReason = typeof reasons[number];
export type EvidenceRecord = {
  sample: string;
  transcript: string;
  transcript_status: string;
  cds_bp: number;
  reason: ReviewReason;
  context: typeof contexts[number];
  projection?: string | null;
  projection_status?: string | null;
  chain?: number | null;
  query?: string | null;
  strand?: "+" | "-" | null;
} & Partial<Record<typeof metrics[number] | typeof coordinates[number], number | null>>;

export interface EvidenceReport {
  schema_version: 1;
  synthetic: boolean;
  min_bp: number;
  min_fraction: number;
  records: EvidenceRecord[];
}

function check(condition: unknown, field: string): asserts condition {
  if (!condition) throw new TypeError("Invalid TOGA2 Evidence field " + field);
}

function object(value: unknown): value is Record<string, unknown> {
  return value !== null && typeof value === "object" && !Array.isArray(value);
}

function text(value: unknown): value is string {
  return typeof value === "string" && value.trim().length > 0;
}

function count(value: unknown): value is number {
  return typeof value === "number" && Number.isSafeInteger(value) && value >= 0;
}

function validateRow(row: unknown, index: number): asserts row is EvidenceRecord {
  const path = "records[" + index + "]";
  check(object(row), path);
  for (const key of ["sample", "transcript", "transcript_status"]) {
    check(text(row[key]), path + "." + key);
  }
  check(count(row.cds_bp) && row.cds_bp > 0, path + ".cds_bp");
  check(reasons.some(r => r === row.reason), path + ".reason");
  check(contexts.some(c => c === row.context), path + ".context");
  const missing = unavailable.some(r => r === row.reason);
  const projected = row.reason !== "NO_PROJECTION";
  for (const key of ["projection", "projection_status"]) {
    check(projected ? text(row[key]) : row[key] == null, path + "." + key);
  }
  const hasChainId = !missing || row.reason === "CHAIN_NOT_FOUND";
  check(hasChainId ? count(row.chain) : row.chain == null, path + ".chain");
  if (missing) {
    check(row.context === row.reason, path + ".context");
    for (const key of ["query", "strand", ...metrics, ...coordinates]) {
      check(row[key] == null, path + "." + key);
    }
    return;
  }
  check(!unavailable.some(c => c === row.context), path + ".context");
  check(text(row.query), path + ".query");
  check(row.strand === "+" || row.strand === "-", path + ".strand");
  for (const key of metrics) check(count(row[key]), path + "." + key);
  const m = row as Record<typeof metrics[number], number>;
  check(partition.reduce((n, key) => n + m[key], 0) === row.cds_bp, path + ".cds_bp partition");
  check(m.aligned_known_bp + m.aligned_N_bp === m.target_bp, path + ".target_bp");
  check(m.left_known_bp <= m.left_bp && m.right_known_bp <= m.right_bp, path + ".flanks");
  check(m.gap_N_bp <= m.gap_query_bp, path + ".gap_N_bp");
  if (row.reason !== "UNANCHORED") {
    check(m.outside_bp === 0, path + ".outside_bp");
    const flags = [m.aligned_N_bp && "ALIGNED_N", m.empty_gap_cds_bp && "EMPTY_GAP",
      m.masked_gap_cds_bp && "MASKED_GAP", m.other_gap_cds_bp && "OTHER_GAP"].filter(Boolean);
    check(row.reason === (flags.length > 1 ? "MIXED" : flags[0] ?? "ALIGNED"), path + ".reason");
  }
  if (row.context === "UNANCHORED") {
    check(row.reason === "UNANCHORED", path + ".reason");
    for (const key of coordinates) check(row[key] == null, path + "." + key);
  } else {
    check(count(row.query_start) && count(row.query_end) && row.query_end >= row.query_start,
      path + ".query interval");
    check(count(row.query_N_bp) && row.query_N_bp <= row.query_end - row.query_start,
      path + ".query_N_bp");
    check(Number.isSafeInteger(row.ref_minus_query_bp), path + ".ref_minus_query_bp");
  }
}

/** Parse JSON or validate a decoded report. Preserve every original TOGA2 label. */
export function parseReport(input: unknown): EvidenceReport {
  const value: unknown = typeof input === "string" ? JSON.parse(input) : input;
  check(object(value), "report");
  check(value.schema_version === 1, "schema_version");
  check(typeof value.synthetic === "boolean", "synthetic");
  check(count(value.min_bp) && value.min_bp > 0, "min_bp");
  check(typeof value.min_fraction === "number" && value.min_fraction > 0 && value.min_fraction <= 1,
    "min_fraction");
  check(Array.isArray(value.records), "records");
  for (const [index, row] of value.records.entries()) validateRow(row, index);
  return { schema_version: 1, synthetic: value.synthetic, min_bp: value.min_bp,
    min_fraction: value.min_fraction, records: value.records };
}

/** Count review rows, including explicit missing projections, without scoring biological outcomes. */
export function summarize(report: EvidenceReport) {
  const samples = new Set<string>();
  const byReason = Object.fromEntries(reasons.map(r => [r, 0])) as Record<ReviewReason, number>;
  for (const row of report.records) {
    samples.add(row.sample);
    byReason[row.reason]++;
  }
  return { rows: report.records.length, samples: samples.size, byReason,
    unanchored: byReason.UNANCHORED };
}

/** Preserve input order. A sample and transcript may have several alternative chains. */
export function groupProjections(report: EvidenceReport) {
  type Group = Pick<EvidenceRecord, "sample" | "transcript" | "transcript_status">
    & { records: EvidenceRecord[] };
  const groups = new Map<string, Group>();
  for (const row of report.records) {
    const { sample, transcript, transcript_status } = row;
    const key = JSON.stringify([sample, transcript]);
    const group = groups.get(key);
    if (group) {
      check(group.transcript_status === transcript_status, "conflicting transcript_status");
      group.records.push(row);
    } else {
      groups.set(key, { sample, transcript, transcript_status, records: [row] });
    }
  }
  return Array.from(groups.values());
}
