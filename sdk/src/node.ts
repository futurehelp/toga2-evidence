/** Node-only entry point. The root entry point has no Node or Python imports. */
import { execFile, spawn, type ChildProcess } from "node:child_process";
import { constants } from "node:fs";
import { copyFile, mkdtemp, readFile, rm, writeFile } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join, resolve } from "node:path";
import { fileURLToPath } from "node:url";
import { promisify } from "node:util";
import { parseReport, type EvidenceReport } from "./index.js";

const run = promisify(execFile);
const engine = fileURLToPath(new URL("../python/review_losses.py", import.meta.url));

export interface Locus {
  sample: string;
  summary: string;
  bed: string;
  chain: string;
  query2bit: string;
  left: string;
  target: string;
  right: string;
}

export interface ReviewOptions {
  /** Python 3.10+ interpreter in an environment containing py2bit. */
  python?: string;
  /** New file only. The viewer shows sample and projection identifiers. */
  html?: string;
  minFraction?: number;
  minBp?: number;
  signal?: AbortSignal;
}

/** Read the packaged synthetic report. No Python or network required. */
export async function demo(options: Pick<ReviewOptions, "html"> = {}): Promise<EvidenceReport> {
  const report = parseReport(await readFile(new URL("../demo/demo.json", import.meta.url), "utf8"));
  if (options.html !== undefined) {
    await copyFile(new URL("../demo/demo.html", import.meta.url), options.html, constants.COPYFILE_EXCL);
  }
  return report;
}

/** Audit saved alignments. Python runs as a subprocess, without shell interpolation. */
export async function reviewManifest(manifest: string, options: ReviewOptions = {}): Promise<EvidenceReport> {
  const args = ["-B", engine, "--manifest", resolve(manifest)];
  if (options.html !== undefined) args.push("--html", resolve(options.html));
  if (options.minFraction !== undefined) args.push("--min-fraction", String(options.minFraction));
  if (options.minBp !== undefined) args.push("--min-bp", String(options.minBp));
  const { stdout } = await run(options.python ?? process.env.PYTHON ?? "python3", args,
    { signal: options.signal, encoding: "utf8", maxBuffer: 64 * 1024 * 1024 });
  return parseReport(stdout);
}

/** File paths are relative to the current working directory. */
export async function reviewLoci(loci: readonly Locus[], options: ReviewOptions = {}): Promise<EvidenceReport> {
  if (!loci.length) throw new Error("Supply at least one locus");
  const rows = ["sample\tsummary\tbed\tchain\tquery_2bit\tleft\ttarget\tright"];
  for (const { sample, summary, bed, chain, query2bit, left, target, right } of loci) {
    const files = [summary, bed, chain, query2bit];
    const fields = [sample, ...files, left, target, right];
    if (fields.some(s => typeof s !== "string" || !s.trim() || /[\t\r\n\0]/.test(s))) {
      throw new Error("All fields must be nonempty single-line values without tabs");
    }
    rows.push([sample, ...files.map(p => resolve(p)), left, target, right]
      .map(s => '"' + s.replaceAll('"', '""') + '"').join("\t"));
  }
  const dir = await mkdtemp(join(tmpdir(), "toga2-evidence-"));
  try {
    const manifest = join(dir, "inputs.tsv");
    await writeFile(manifest, rows.join("\n") + "\n", { mode: 0o600 });
    return await reviewManifest(manifest, options);
  } finally {
    await rm(dir, { recursive: true, force: true });
  }
}

/** Launch a separately installed native TOGA2 CLI. Listen for error and close on the returned process. */
export function runToga2(args: readonly string[], options: {
  executable?: string; cwd?: string; signal?: AbortSignal;
} = {}): ChildProcess {
  return spawn(options.executable ?? "toga2.py", args, {
    cwd: options.cwd, signal: options.signal, stdio: "inherit", shell: false,
  });
}
