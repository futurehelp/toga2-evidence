# TOGA2 Evidence SDK (@toga2-sdk/evidence)

[![npm version](https://img.shields.io/npm/v/%40toga2-sdk%2Fevidence?color=14756a)](https://www.npmjs.com/package/@toga2-sdk/evidence)
[![Evidence and SDK tests](https://github.com/futurehelp/toga2-evidence/actions/workflows/evidence.yml/badge.svg?branch=main)](https://github.com/futurehelp/toga2-evidence/actions/workflows/evidence.yml)
[![Node.js 20 or newer](https://img.shields.io/badge/node-%E2%89%A520-28534b)](https://nodejs.org/)
[![MIT license](https://img.shields.io/badge/license-MIT-234460)](https://github.com/futurehelp/toga2-evidence/blob/main/LICENSE)

`@toga2-sdk/evidence` is a TypeScript library and command-line tool for reviewing gene projections from [Hiller Lab’s TOGA2](https://github.com/hillerlab/TOGA2). It helps researchers investigate why a gene appears missing from a genome assembly.

- **Review a locus.** See how many coding bases align, where sequence is unknown, and whether neighboring genes support the location on the same alignment chain.
- **Compare alternatives.** Group projections by sample and transcript while preserving the original TOGA2 status of each projection.
- **Share evidence.** Generate a self-contained HTML report for colleagues or use the typed JSON report in a browser or Node.js application.

[Download the interactive example](https://github.com/futurehelp/toga2-evidence/releases/download/sdk-v0.1.0/demo.html) · [Source code](https://github.com/futurehelp/toga2-evidence) · [Methods and validation](https://github.com/futurehelp/toga2-evidence#inside-the-analysis)

## Contents

- [Installation](#installation) and [version compatibility](#versioning-and-compatibility)
- [Usage](#usage) in [Node.js](#nodejs) and [browsers](#browsers-and-nextjs)
- [Command line](#command-line) and [two downloadable example assemblies](#review-two-synthetic-assemblies)
- [Working with your own data](#bring-your-own-toga2-files)
- [Interpreting results](#interpreting-results) and [API reference](#api-reference)
- [Troubleshooting](#troubleshooting) and [migration](#migrating)
- [Development](#developing), [attribution and license](#attribution-and-license)

## Installation

Choose one package manager. The SDK ships with TypeScript declarations, an offline demo and no runtime npm dependencies.

```sh
npm install @toga2-sdk/evidence
# or
pnpm add @toga2-sdk/evidence
# or
yarn add @toga2-sdk/evidence
```

### First report

Run this from your project directory after installation. The demo uses six synthetic projections and works offline without Python, TOGA2 or a genome download.

```sh
npx --no-install toga2-evidence --demo --html demo.html > demo.json
```

Open `demo.html` in a browser and expand **Unknown replacement** and **Empty query interval**. Both have zero aligned coding bases. The difference appears in the sequence between the flanking genes.

| Observation | Unknown replacement | Empty query interval |
|---|---:|---:|
| Reference coding sequence (CDS) | 80 bp | 80 bp |
| Aligned coding bases | 0 | 0 |
| Query bases in the gap | 100 | 0 |
| Unknown query bases (Ns) | 100 | 0 |
| Review code | `MASKED_GAP` | `EMPTY_GAP` |

The first assembly has space for the gene but no readable sequence there. The second has no intervening bases. A deletion and an assembly collapse can produce that same second pattern. **Check independent reads before interpreting an empty gap as gene loss.**

![Two synthetic assemblies in the offline report. Purple marks an N-containing gap and red marks an empty query interval.](https://raw.githubusercontent.com/futurehelp/toga2-evidence/1a48e9360b96c584e807c64819a38c4fb18576c1/docs/paired-controls.png)

*The paired example below uses illustrative input labels. Bars show how many reference coding bases fall in each category. They do not show genomic positions.*

### What the two assemblies tell us

A **reference genome** supplies the annotated gene. A **query assembly** is the reconstructed DNA sequence we want to compare with it. TOGA2 uses an alignment, called a **chain**, to project the reference gene onto the query. A projection describes a possible location for that gene.

In this example, the reference gene has two 40-base coding exons separated by a 20-base intron. The intron is removed during RNA splicing. The full interval spans 100 bases, but only 80 belong to the coding sequence. This distinction explains why a report can show **100 unknown query bases** alongside **80 affected reference coding bases**.

```text
Reference     LEFT | exon 40 | intron 20 | exon 40 | RIGHT
Query A       LEFT |         100 unknown bases     | RIGHT
Query B       LEFT | RIGHT
```

The flanking genes serve as landmarks. When both align on one chain, they help locate the intervening region. A conserved neighborhood supports the proposed location, but additional evidence is needed to establish that a gene is intact, expressed or functional.

<details>
<summary>Follow a projection from the neighboring genes to a review decision</summary>

```mermaid
flowchart TD
    A["A gene appears to be missing"] --> B{"Do both neighboring genes have<br/>support on the same chain?"}
    B -->|No| C["UNANCHORED<br/>Check alternative chains"]
    B -->|Yes| D{"What spans the coding region?"}
    D -->|Aligned bases| E["Check for Ns and disruptions<br/>in the reading frame"]
    D -->|A gap with Ns| F["MASKED_GAP<br/>Seek better sequence"]
    D -->|An empty gap| G["EMPTY_GAP<br/>Check independent reads"]
    D -->|Other sequence| H["OTHER_GAP<br/>Inspect the local alignment"]
    classDef primary fill:#143f45,color:#fff,stroke:#143f45
    classDef review fill:#e5f2ef,color:#143f45,stroke:#14756a
    classDef uncertain fill:#fff1ce,color:#523b14,stroke:#b98024
    class A primary
    class E,F,G,H review
    class C uncertain
```

</details>

## Versioning and compatibility

**SDK 0.1.1** expands the guide and adds downloadable examples. It uses the same executable code and JSON schema as SDK 0.1.0. The SDK and native TOGA2 have separate version numbers.

| Task | Entry point | Requirements |
|---|---|---|
| Read an HTML report | Open the file | A modern browser |
| Validate and summarize JSON | `@toga2-sdk/evidence` | Browser with an ES module build or Node 20+ |
| Run the demo | `@toga2-sdk/evidence/node` or CLI | Node 20+ |
| Audit saved alignments | Node entry or CLI | Node 20+, Python 3.10+ and `py2bit` |
| Launch TOGA2 itself | `runToga2` | Separately installed native TOGA2 and its dependencies |

We tested the reader against the TOGA2 **v2.0.12** loss-summary format. The current report has `schema_version: 1`. Check new upstream formats with known controls before analyzing a cohort.

## Usage

### Node.js

Save this example as `review.mjs` and run `node review.mjs`. The same imports work in TypeScript projects that use ES modules.

```ts
import { groupProjections, summarize } from "@toga2-sdk/evidence"
import { demo } from "@toga2-sdk/evidence/node"

const report = await demo()
const { rows, samples, unanchored } = summarize(report)
console.log({ rows, samples, unanchored })

for (const group of groupProjections(report)) {
  for (const row of group.records) {
    if (row.reason === "EMPTY_GAP" || row.reason === "MASKED_GAP") {
      console.log(row.reason, row.target_bp, row.gap_query_bp)
    }
  }
}
```

The demo prints these three lines.

```text
{ rows: 6, samples: 6, unanchored: 1 }
MASKED_GAP 0 100
EMPTY_GAP 0 0
```

A row usually represents one alignment chain. Multiple chains can describe a single transcript. Use `groupProjections` to inspect alternatives together before counting loci. An unavailable projection still gets a row, with missing measurements left blank.

### Browsers and Next.js

Use the package root to validate a report selected by the reader. This example reads a local file in the browser and returns aggregate counts. It sends no data to a server.

```ts
import { parseReport, summarize } from "@toga2-sdk/evidence"

export async function readSelection(file: File) {
  const report = parseReport(await file.text())
  return summarize(report)
}
```

Import `@toga2-sdk/evidence/node` only in a trusted Node.js process. The alignment reader launches Python and requires a filesystem. For a web dashboard, run the review in an approved analysis environment and pass a reviewed JSON export to the browser.

## Command line

The package installs the `toga2-evidence` command. It writes JSON to standard output and optionally creates an offline HTML report.

```sh
npx --no-install toga2-evidence --help
npx --no-install toga2-evidence --demo > six-examples.json
```

| Option | Behavior |
|---|---|
| `--demo` | Load the six built-in examples with fixed thresholds |
| `--manifest FILE` | Read a tab-separated batch of saved runs |
| `--html FILE` | Write an HTML report to a **new** path |
| `--python PATH` | Choose the interpreter for a manifest run. Defaults to `PYTHON`, then `python3` |
| `--min-bp N` | Require at least this many aligned non-N coding bases on **each** flank. Default 30 |
| `--min-fraction F` | Require this fraction of **each** flank’s coding sequence to align to non-N bases. Default 0.5, range (0, 1] |

Choose one input mode. Shell redirection with `>` can replace a JSON file, so use a fresh filename for each run.

## Review two synthetic assemblies

This exercise takes the same two cases through the actual file readers. The [1.8 kB example archive](https://raw.githubusercontent.com/futurehelp/toga2-evidence/1a48e9360b96c584e807c64819a38c4fb18576c1/sdk/examples/paired-controls.zip) contains a BED12 reference, two UCSC chains, two 2bit assemblies, two example loss summaries and a manifest. The [generator](https://github.com/futurehelp/toga2-evidence/blob/1a48e9360b96c584e807c64819a38c4fb18576c1/sdk/examples/paired_controls.py) documents every input.

Use a Python 3.10+ environment with `py2bit`. The following commands work from the same project directory on macOS or Linux.

```sh
python3 -m venv .venv
.venv/bin/python -m pip install py2bit==1.0.2
curl -fL https://raw.githubusercontent.com/futurehelp/toga2-evidence/1a48e9360b96c584e807c64819a38c4fb18576c1/sdk/examples/paired-controls.zip -o paired-controls.zip
.venv/bin/python -m zipfile -e paired-controls.zip .
npx --no-install toga2-evidence --manifest paired-controls/runs.tsv \
  --python .venv/bin/python --html paired.html > paired.json
```

Open `paired.html` to reproduce the two rows pictured above. The `masked` sample has 80 coding bases across a gap containing 100 Ns. The extra 20 bases are intronic. The `empty` sample has 80 coding bases across a gap containing zero query bases.

### Review a locus from code

The following snippet reads one of the extracted examples. Substitute your own matched files and transcript names for a real run.

```ts
import { reviewLoci } from "@toga2-sdk/evidence/node"

const result = await reviewLoci([{
  sample: "masked",
  summary: "paired-controls/masked.tsv",
  bed: "paired-controls/reference.bed",
  chain: "paired-controls/masked.chain",
  query2bit: "paired-controls/masked.2bit",
  left: "LEFT",
  target: "TARGET",
  right: "RIGHT",
}], { python: ".venv/bin/python", minBp: 30, minFraction: 0.5 })

console.log(result.records[0]?.reason) // MASKED_GAP
```

### Bring your own TOGA2 files

Use the matching reference and query from the run that produced each loss summary. For multiple loci, create a **tab-separated** manifest. Supply a unique `sample` and `target` pair per row.

```tsv
sample	summary	bed	chain	query_2bit	left	target	right
masked	masked.tsv	reference.bed	masked.chain	masked.2bit	LEFT	TARGET	RIGHT
empty	empty.tsv	reference.bed	empty.chain	empty.2bit	LEFT	TARGET	RIGHT
```

| Input | Required content |
|---|---|
| `summary` | TOGA2 `loss_summary.tsv` with `level`, `entry` and `status` columns |
| `bed` | BED12 transcript names and coding intervals from the same reference assembly |
| `chain` | Plain or gzipped UCSC chain file with the original projection IDs |
| `query_2bit` | Matching query assembly, including hard-masked N blocks |
| `left`, `target`, `right` | Three distinct transcript IDs on one chromosome, in increasing genomic order, with nonoverlapping coding spans |

Manifest paths resolve from the manifest’s directory. Paths in `reviewLoci` resolve from the process working directory. Each manifest row scans its specified files separately.

```ts
import { reviewManifest } from "@toga2-sdk/evidence/node"

const batch = await reviewManifest("paired-controls/runs.tsv", {
  python: ".venv/bin/python",
  signal: AbortSignal.timeout(120_000),
})
console.log(batch.records.map(row => row.reason)) // ["MASKED_GAP", "EMPTY_GAP"]
```

## Interpreting results

Each report has a `records` array. Start with `transcript_status` and `projection_status`, which preserve the caller’s labels. Then examine `context` for the region between the flanks and `reason` for the coding sequence on this chain. A gap in an intron can yield `context: QUERY_GAP` alongside `reason: ALIGNED`.

| Review code | Observation | Follow-up |
|---|---|---|
| `UNANCHORED` | At least one flank lacks support | Check the locus, neighboring transcripts and alternate chains |
| `ALIGNED` | All reference coding bases align to non-N sequence | Examine substitutions, frameshifts and splice sites |
| `ALIGNED_N` | At least one aligned coding position is unknown | Check independent coverage at those positions |
| `MASKED_GAP` | A gap spanning coding sequence contains query Ns | Investigate assembly completeness |
| `EMPTY_GAP` | A gap spanning coding sequence has no query bases | Seek independent support across the putative junction |
| `OTHER_GAP` | Unaligned query sequence is present without Ns | Inspect the local alignment and alternative copies |
| `MIXED` | More than one type of coding disruption occurs | Review each component separately |
| `NO_PROJECTION` | No projection row for this transcript | Check the summary and transcript ID |
| `CHAIN_NOT_FOUND` | The selected chain is absent | Check that the chain file came from this run |
| `UNSUPPORTED_PROJECTION` | A complex or fragmented ID cannot be assigned to one chain | Inspect the original projection components |

### Counting bases without double counting

When a chain is available, the following six fields partition the reference CDS. Their sum must equal `cds_bp`.

| Field | Reference coding bases counted |
|---|---|
| `aligned_known_bp` | Aligned to a non-N query base, including substitutions |
| `aligned_N_bp` | Aligned to an N |
| `empty_gap_cds_bp` | Across a gap with zero query bases |
| `masked_gap_cds_bp` | Across a gap containing at least one query N |
| `other_gap_cds_bp` | Across a nonempty gap containing no Ns |
| `outside_bp` | Outside this chain’s span |

`gap_N_bp` counts **query** Ns in gaps that touch coding sequence. The reviewer counts a gap once even when it spans several exons. Never add query Ns to reference CDS counts. Within an unaligned gap the exact correspondence between bases is unknown.

The default flank rule requires **both** 30 non-N coding bases and 50% of that flank’s CDS. A 100-base flank therefore requires 50 bases. The rule applies separately to each neighbor on one chain. These thresholds guide review and have no calibration as probabilities of gene loss.

> **Scientific scope**
>
> A simulated assembly collapse still produced a loss call in our controls. An empty gap alone cannot distinguish that artifact from a biological deletion. Preserve unresolved calls, inspect alternative loci and seek independent sequencing evidence before drawing a conclusion. The SDK does not estimate a false-positive rate.

## API reference

### `@toga2-sdk/evidence`

| Export | Return value and behavior |
|---|---|
| `parseReport(input)` | Returns an `EvidenceReport` from JSON text or a decoded object. Checks the schema, codes, aligned totals and coding-base partition. Invalid input throws `SyntaxError` or `TypeError`. |
| `summarize(report)` | Returns `{ rows, samples, byReason, unanchored }`. Counts include explicit unavailable rows. |
| `groupProjections(report)` | Returns ordered groups keyed by sample and transcript. Keeps each group’s `records` and rejects conflicting transcript labels. |

Exported types include `EvidenceReport`, `EvidenceRecord` and `ReviewReason`. A valid JSON structure cannot certify sample provenance or biological accuracy.

### `@toga2-sdk/evidence/node`

| Export | Return value and behavior |
|---|---|
| `demo({ html }?)` | Resolves to the bundled `EvidenceReport` and optionally copies its viewer |
| `reviewLoci(loci, options?)` | Resolves to an `EvidenceReport` from a nonempty array of `Locus` objects |
| `reviewManifest(path, options?)` | Resolves to an `EvidenceReport` using a TSV manifest |
| `runToga2(args, options?)` | Returns a Node `ChildProcess` for an installed TOGA2 executable, inheriting standard streams |

`ReviewOptions` accepts `python`, `html`, `minBp`, `minFraction` and an `AbortSignal` as `signal`. The `Locus` property `query2bit` corresponds to the TSV column `query_2bit`.

<details>
<summary>SDK architecture and execution boundaries</summary>

```mermaid
flowchart TD
    B["Browser or Node"] --> P["parseReport<br/>JSON schema and count checks"]
    N["Node.js"] --> D["demo<br/>bundled examples"]
    N --> L["reviewLoci or reviewManifest"]
    N --> T["runToga2<br/>external executable"]
    T -->|Saved files| L
    L --> R["Python reviewer and py2bit<br/>reference CDS, chains, query masks"]
    R -->|Optional| H["Offline HTML"]
    R --> P
    D --> P
    P --> E["EvidenceReport"]
    E --> S["summarize<br/>counts and review codes"]
    E --> G["groupProjections<br/>all alternatives per transcript"]
    classDef primary fill:#143f45,color:#fff,stroke:#143f45
    classDef output fill:#d9efeb,color:#123f39,stroke:#24786c
    class B,N,E primary
    class H,S,G output
```

</details>

### Native TOGA2

The SDK bundles the review modules. For whole-genome annotation, install [TOGA2 and its native dependencies](https://github.com/futurehelp/toga2-evidence#installation) separately. The selected executable determines which preprocessing fixes are used. Running the reviewer over saved files preserves all original calls.

```ts
import { once } from "node:events"
import { runToga2 } from "@toga2-sdk/evidence/node"

const child = runToga2(["--help"], { executable: "/opt/TOGA2/toga2.py" })
const [code] = await once(child, "close")
if (code !== 0) throw new Error("TOGA2 exited unsuccessfully")
```

The default executable is `toga2.py` on `PATH`. The launcher accepts `executable`, `cwd` and `signal`. Choose trusted paths and arguments locally. Never expose unrestricted executable selection to a web client.

## Troubleshooting

| Symptom | What to check |
|---|---|
| `EEXIST` writing HTML | Supply a fresh path. The writer preserves existing files. |
| `py2bit` is missing | Run `.venv/bin/python -m pip show py2bit` and supply that interpreter with `--python`. |
| Invalid BED or query chromosome length | Confirm the reference build, query assembly, sequence names and chromosome sizes all belong to the same run. |
| No transcript status | Use a transcript ID from the supplied loss summary. Confirm it also appears in BED column four. |
| Node reports a buffer limit | Split large manifests. Node captures up to 64 MiB of JSON per invocation. Each row scans its input files separately. |
| A browser build imports `node:child_process` | Move the Node entry to the server or analysis environment. Import the root package in client code. |

**Data handling.** Reports contain the sample names and projection identifiers you provide. Use an approved environment for restricted genomes. Review exported files before sharing them, including HTML files that work offline.

## Migrating

If you installed the original unscoped GitHub tarball, remove `toga2-evidence` before installing `@toga2-sdk/evidence`. Change imports to `@toga2-sdk/evidence` and `@toga2-sdk/evidence/node`. The CLI name stays `toga2-evidence`. Existing schema v1 reports remain compatible.

## Developing

From the [source checkout](https://github.com/futurehelp/toga2-evidence), use Node 22+, npm and Python 3.10+. The build copies the review modules and license from the parent project and generates the demo from synthetic inputs.

```sh
cd sdk
npm ci
npm test
npm pack
```

[Run the native regression tests](https://github.com/futurehelp/toga2-evidence#validation) after building the native modules. To [report an issue](https://github.com/futurehelp/toga2-evidence/issues), include the SDK version, TOGA2 revision, a minimal synthetic example, and expected and observed output. Keep private sequences and sample identifiers out of issue reports.

## Attribution and license

[Hiller Lab](https://github.com/hillerlab) developed [TOGA2](https://github.com/hillerlab/TOGA2). This independent SDK and review extension are maintained in [futurehelp/toga2-evidence](https://github.com/futurehelp/toga2-evidence). Please cite the original TOGA2 work when using its projections.

[MIT license](https://github.com/futurehelp/toga2-evidence/blob/main/LICENSE) · [npm package](https://www.npmjs.com/package/@toga2-sdk/evidence) · [GitHub repository](https://github.com/futurehelp/toga2-evidence)
