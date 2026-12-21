# TOGA2 Evidence SDK

Review individual TOGA2 projections from TypeScript. The browser entry reads saved JSON. The Node entry can audit local alignments or launch a separately installed TOGA2 executable. The [full project](https://github.com/futurehelp/toga2-evidence) is an independent extension of [Hiller Lab’s TOGA2](https://github.com/hillerlab/TOGA2).

```mermaid
flowchart TD
    A["Choose an entry point"] --> B["Browser or Node<br/>toga2-evidence"]
    A --> C["Node only<br/>toga2-evidence/node"]
    B --> D["parseReport<br/>check schema and base counts"]
    C --> E["demo<br/>packaged synthetic report"]
    C --> F["reviewLoci or reviewManifest<br/>bundled Python review plus py2bit"]
    C --> G["runToga2<br/>external executable"]
    G -->|Saved run files| F
    E --> H["EvidenceReport"]
    F --> H
    D --> H
    H --> I["summarize<br/>counts by review reason"]
    H --> J["groupProjections<br/>preserve alternative chains"]
    classDef active fill:#143f45,color:#fff,stroke:#143f45
    class A,H active
```

## Install a release

Node 20+ with ESM. The package has no runtime npm dependencies. Install the versioned GitHub asset without cloning the source repository.

```sh
npm install https://github.com/futurehelp/toga2-evidence/releases/download/sdk-v0.1.0/toga2-evidence-0.1.0.tgz
npx --no-install toga2-evidence --demo --html example.html > example.json
```

The synthetic example contains six illustrative projections and runs offline without Python. An existing HTML destination is never overwritten.

```ts
import { demo } from "toga2-evidence/node"
import { groupProjections, summarize } from "toga2-evidence"

const report = await demo()
const counts = summarize(report)
console.log(counts.rows, counts.unanchored) // 6 and 1
const groups = groupProjections(report)
```

## Browser or Next.js client

Import only the root module in client code. Pass a JSON string or an already decoded object to `parseReport`. It validates schema version 1, integer counts, partition sums, aligned base totals and supported review codes. Invalid input throws `TypeError` or a JSON syntax error. Structural validation cannot authenticate the underlying assembly.

```ts
import { parseReport, summarize } from "toga2-evidence"

export async function readSelection(file: File) {
  const report = parseReport(await file.text())
  return summarize(report)
}
```

`summarize` counts rows, including explicit missing projections. `groupProjections` groups by sample and transcript, keeps every alternative and rejects inconsistent transcript labels. Multiple projections can refer to the same physical locus.

## Review your own run

Use a local Node process or a trusted server environment. Install `py2bit` in Python 3.10+ with `python3 -m pip install py2bit==1.0.2`. Select its interpreter through `python` in the options or the `PYTHON` environment variable. The default is `python3`. You do not need a TOGA2 installation for a saved run.

```ts
import { reviewLoci } from "toga2-evidence/node"

const report = await reviewLoci([{
  sample: "assembly-A",
  summary: "./run/toga/loss_summary.tsv",
  bed: "./reference.bed",
  chain: "./run/project.chain",
  query2bit: "./query.2bit",
  left: "TX_LEFT",
  target: "TX_TARGET",
  right: "TX_RIGHT",
}], { minFraction: 0.5, minBp: 30, html: "review.html" })

for (const row of report.records) {
  console.log(row.transcript, row.projection, row.transcript_status, row.reason)
}
```

Use **the exact inputs from the same run**. Provide distinct BED12 transcript names with nonoverlapping coding spans on one chromosome, in ascending genomic order regardless of transcription strand. Each flank must meet both minimums in aligned non-N coding bases. Transcript, projection and gene-level statuses have different meanings. The report preserves the first two and makes no gene-level decision.

### Batch manifest

Use a tab-delimited file with the following header and one row per unique sample and target. Manifest paths resolve relative to the manifest. Paths passed to `reviewLoci` resolve from the process working directory.

```tsv
sample	summary	bed	chain	query_2bit	left	target	right
assembly-A	run/toga/loss_summary.tsv	reference.bed	run/project.chain	query.2bit	TX_LEFT	TX_TARGET	TX_RIGHT
```

```sh
npx --no-install toga2-evidence --manifest runs.tsv --html review.html > review.json
```

```ts
import { reviewManifest } from "toga2-evidence/node"

const report = await reviewManifest("runs.tsv", {
  minBp: 30,
  minFraction: 0.5,
  signal: AbortSignal.timeout(120_000),
})
```

The reviewer accepts plain or gzip-compressed UCSC chain files. It scans each run separately for each row. Split large batches into separate manifests. Node captures at most 64 MiB of JSON per run. For larger output use the Python CLI directly from the source checkout.

```sh
python3 src/python/utils/review_losses.py --manifest runs.tsv --html review.html > review.json
```

## Native pipeline access

`runToga2` forwards an argument array to the installed executable using inherited standard streams. The executable, environment, genomes, submodules, Nextflow and compute are managed separately. Install this project's patched checkout if you need its preprocessing fixes. The SDK never downloads or builds that pipeline at install time.

```ts
import { once } from "node:events"
import { runToga2 } from "toga2-evidence/node"

const proc = runToga2(["--help"], { executable: "/opt/TOGA2/toga2.py" })
const [exitCode] = await once(proc, "close")
if (exitCode !== 0) throw new Error("TOGA2 exited unsuccessfully")
```

Use trusted, locally chosen paths and arguments. Never expose unrestricted executable selection or arbitrary filesystem paths to web clients. The reports contain sample identifiers. Do not upload private reports or input files to a public repository.

## Build from source

Run `npm ci`, `npm test` and `npm pack` from `sdk/` with Node 22+, npm and Python 3.10+. The build copies three review modules from the parent project, preserves the original MIT license and generates the demo. It excludes raw inputs, alignment files, native binaries and private reports.

Read the [evidence definitions and limitations](https://github.com/futurehelp/toga2-evidence#inside-the-analysis) before interpreting any result. An empty interval can reflect a deletion or an assembly artifact. A sequence alignment alone cannot establish gene function.
