# TOGA2 Evidence

**When a gene looks lost, which bases can we actually account for?**

An independent extension of [Hiller Lab’s TOGA2](https://github.com/hillerlab/TOGA2/tree/942b45ca9ebcacbff931b34011f0b82192a67523) v2.0.12. It fixes three edge cases in the native preprocessing path and adds a read-only evidence report for existing runs. Each projection keeps its original status. Reviewers can inspect the coding bases underneath it.

[Open the illustrated example](#a-report-you-can-read-offline) · [Download the offline demo](https://github.com/futurehelp/toga2-evidence/releases/download/sdk-v0.1.0/demo.html) · [TypeScript SDK](sdk/README.md) · [Methods](#inside-the-analysis) · [Reproduce the checks](#validation)

> **A useful first comparison**
>
> Open “Unknown replacement” and “Empty query interval” in the demo. Both have zero aligned coding bases. One has 100 unknown query bases between the anchors. The other has no query bases there. Both deserve scrutiny for different reasons.

## What happened to the gene?

A genome assembly is a reconstruction. If a stretch of DNA could not be read, it may appear as a row of **N** letters. An assembly can also leave sequence out entirely. The neighboring genes help us check whether we are looking in the right place.

```mermaid
flowchart TD
    start(["A gene appears to be missing"]) --> place{"Can we locate both<br/>neighboring genes together?"}
    place -->|No| uncertain["The location is uncertain<br/>Check another assembly"]
    place -->|Yes| sequence{"What is between<br/>the neighbors?"}
    sequence -->|Unread letters| gap["Some DNA is unknown<br/>Look for better sequence"]
    sequence -->|No letters| empty["DNA may be absent<br/>or missing from the assembly"]
    sequence -->|Readable letters| present["Compare the DNA<br/>and check the gene structure"]
    empty --> reads["Independent reads can help<br/>distinguish the explanations"]
    classDef ink fill:#143f45,color:#fff,stroke:#143f45
    classDef hold fill:#fff1ce,color:#523b14,stroke:#b98024
    classDef check fill:#d9efeb,color:#123f39,stroke:#24786c
    class start ink
    class uncertain,gap,empty hold
    class present,reads check
```

## A report you can read offline

[Download the example HTML](https://github.com/futurehelp/toga2-evidence/releases/download/sdk-v0.1.0/demo.html) and open it in a browser. Select any row to see the counts. The six examples and input labels are synthetic. The bars show counts grouped by evidence type.

![Six synthetic examples. A single aligned N, a gap containing Ns and an empty query interval have different evidence profiles.](docs/evidence-demo.png)

## User journey

You can explore the example with a browser alone. To review a study, ask the person who ran TOGA2 for a matched set of output and input files. Keep the files on a machine approved for that dataset.

```mermaid
flowchart TD
    A(["What would you like to do?"]) -->|Explore first| B["Download the example report"]
    A -->|Review a study| C["Pick a gene and one neighbor<br/>on either side"]
    B --> D["Open the file in a browser"]
    C --> E["Ask your analyst to run the review<br/>with the original files"]
    E --> D
    D --> F["Select a row and compare<br/>the original call with the DNA counts"]
    F --> G{"Is the location supported<br/>and the DNA readable?"}
    G -->|Unclear| H["Record what is missing<br/>Request independent data"]
    G -->|Yes| I["Discuss the sequence and alternative<br/>explanations with a colleague"]
    H --> J(["Keep observations and conclusions separate"])
    I --> J
    classDef active fill:#143f45,stroke:#143f45,color:#fff
    classDef task fill:#d9efeb,stroke:#24786c,color:#123f39
    class A,J active
    class D,F task
```

## Try it without cloning the repository

Use Node.js 20 or later. The [npm package](https://www.npmjs.com/package/@toga2-sdk/evidence) includes the synthetic report, so the demo works without Python. The original [GitHub release](https://github.com/futurehelp/toga2-evidence/releases/tag/sdk-v0.1.0) uses the unscoped import name `toga2-evidence`.

```sh
npm install @toga2-sdk/evidence
npx --no-install toga2-evidence --demo --html demo.html > demo.json
```

```ts
import { demo } from "@toga2-sdk/evidence/node"
import { groupProjections, summarize } from "@toga2-sdk/evidence"

const report = await demo()
console.log(summarize(report).byReason)
const alternatives = groupProjections(report)
```

| Goal | What to use | Local requirements |
|---|---|---|
| Inspect an example | Downloadable HTML | Browser |
| Validate a saved report | `parseReport`, `summarize`, `groupProjections` | Browser app or Node |
| Review existing TOGA2 results | `reviewLoci` or `reviewManifest` | Node, Python 3.10+ and `py2bit` |
| Review directly in Python | `src/python/utils/review_losses.py` | Python 3.10+ and `py2bit` |
| Run native TOGA2 commands | `runToga2` or `toga2.py` | Separately installed TOGA2 and its native dependencies |
| Use the preprocessing fixes | Build from this checkout | [Original installation instructions](#installation) |

The SDK ships the review modules. Running an installed upstream executable through the SDK still uses that executable’s preprocessing. Existing results stay exactly as supplied.

## Inside the analysis

[Download the zoomable architecture diagram](https://github.com/futurehelp/toga2-evidence/releases/download/sdk-v0.1.0/architecture.svg)

Two entry points serve different questions. The **native preprocessing** path decides which query sequence to inspect before exon realignment. The **read-only review** path reconstructs the evidence for an existing projection. They meet at an explicit contract of a loss summary and its matching reference, chains and query assembly.

```mermaid
flowchart TB
    subgraph PRE["01  ·  Native TOGA2 preprocessing  /  patched checkout"]
      direction TB
      P1["Cython transcriptwise_subchains<br/>single transcript or batched interval"] --> P2{"Does one terminal chain gap<br/>enclose every coding exon?"}
      P2 -->|Yes| P3["Preserve enclosing block<br/>even outside placement bounds"]
      P2 -->|No| P4["Retain partial overlaps<br/>standard exon to block mapping"]
      P3 --> P5{"Spanning chain in either<br/>rejection path?"}
      P4 --> P5
      P5 -->|Standard path| P6["Native exon processing<br/>and CESAR where eligible"]
      P5 -->|Yes| P7{"Query span in bp"}
      P7 -->|Zero| P8["No extraction<br/>empty interval"]
      P7 -->|Positive| P9["Read strand-ordered windows up to 1 Mb<br/>carry trailing N-run length across boundaries"]
      P9 --> P10{"Consecutive Ns reach<br/>assembly gap threshold?"}
      P10 -->|Yes| P11["Projection M"]
      P10 -->|No| P12["Projection L"]
      P8 --> P12
      P6 --> P13["Native downstream processing<br/>and status aggregation"]
      P11 --> P13
      P12 --> P13
    end
    P13 --> S["loss_summary.tsv<br/>preserve transcript and projection labels"]
    subgraph REV["02  ·  Read-only review  /  one projection at a time"]
      direction TB
      S --> ID{"Single supported chain ID?"}
      ID -->|No| NA["Report missing or fragmented projection<br/>do not choose an arbitrary chain"]
      ID -->|Yes| C["Stream selected chain<br/>verify block sums, strand and sequence length"]
      C -->|Absent| NF["CHAIN_NOT_FOUND"]
      BED["BED12 blocks clipped to coding spans<br/>left · target · right in genomic order"] --> X
      C --> X["Intersect coding exons with aligned blocks<br/>and reference gaps on the same chain"]
      BIT["Query 2bit hard masks<br/>forward-coordinate N intervals"] --> MASK["Prefix sums and binary search<br/>reverse strand maps via query length"]
      MASK --> X
      X --> A["Aligned portions<br/>non-N or N by exact coordinate"]
      X --> G["Unaligned portions<br/>empty, N-containing or other query gap"]
      X --> O["CDS outside the chain<br/>retained as uncovered"]
      A --> K["Conserve the complete reference CDS<br/>count each gap once across exons"]
      G --> K
      O --> K
      K --> F{"Both flanks pass non-N support<br/>on this same projection?"}
      F -->|No| U["UNANCHORED<br/>retain observations and withhold inference"]
      F -->|Yes| V["Report aligned, N, gap or mixed evidence<br/>keep interval context separate"]
    end
    subgraph RPT["03  ·  Review outputs"]
      direction TB
      U --> R["One record per original projection<br/>or an explicit unavailable record"]
      V --> R
      NA --> R
      NF --> R
      R --> H["Offline HTML<br/>expand base counts and anchors"]
      R --> J["Versioned JSON<br/>TypeScript validates partitions and statuses"]
      J --> T["Group by sample and transcript<br/>retain every alternative chain"]
    end
    classDef ink fill:#143f45,color:#fff,stroke:#143f45
    classDef hold fill:#fff1ce,color:#523b14,stroke:#b98024
    classDef check fill:#d9efeb,color:#123f39,stroke:#24786c
    classDef standard fill:#f5f8fa,stroke:#77949c,color:#163f45
    class P2,P4,P5,P6,P8,P11,P12,P13,ID,C,BED,BIT,MASK,A,G,O,V standard
    style PRE fill:#f1f8f6,stroke:#6b9e93,color:#153c37
    style REV fill:#f1f6fb,stroke:#7f9eb7,color:#18384f
    style RPT fill:#f7f3eb,stroke:#ad9565,color:#503d24
    class P1,S,R ink
    class U,NA,NF,P10,P7,F hold
    class P3,P9,X,K,J,H,T check
```

### Coordinate contract

All intervals are zero-based and half-open. For a reference block starting at `t` and a strand-oriented query block starting at `q`, intersect each coding exon with the reference block. Its aligned portion `[a,b)` maps to `[q+a−t,q+b−t)`. For a reverse chain, the forward query interval for `[u,v)` is `[Q−v,Q−u)`, where `Q` is the query chromosome length.

**Conservation check.** For every available chain the following six disjoint counts must sum to the target’s reference coding length.

$$
|C| = A_{known} + A_N + G_{empty} + G_{masked} + G_{other} + O
$$

| Term | JSON field | Interpretation |
|---|---|---|
| $A_{known}$ | `aligned_known_bp` | Aligned to a non-N query position. Identity and reading frame still need checking. |
| $A_N$ | `aligned_N_bp` | Aligned to an unknown query base, even a single N. |
| $G_{empty}$ | `empty_gap_cds_bp` | Reference CDS crosses a gap with zero query bases. |
| $G_{masked}$ | `masked_gap_cds_bp` | Reference CDS crosses a gap containing at least one query N. Base-to-base correspondence is unknown. |
| $G_{other}$ | `other_gap_cds_bp` | The unaligned interval contains query sequence with no N. |
| $O$ | `outside_bp` | Reference CDS lies outside the chain span. |

For each flank $f$, the default review rule requires $A_{known}(f) \ge \max(30, 0.5\,|C_f|)$. These are configurable review thresholds. They have no calibration as a probability of loss. Each flank is checked separately on the **same** chain. Two partial chains cannot rescue one another.

**Two distinct N measurements.** `query_N_bp` covers the entire interval between the inner aligned flank edges. `gap_N_bp` counts Ns only in query gaps whose corresponding reference interval touches coding sequence. A shared gap is counted once even when it spans several exons. An aligned N is tracked separately. A gap with 100 Ns and 80 coding bases in its reference span contributes 100 to `gap_N_bp` and 80 to `masked_gap_cds_bp`. Never add those counts.

### Reading the result

- `context` describes the broad genomic interval. An intronic N can produce `QUERY_GAP` while `reason` is `ALIGNED`.
- `reason` describes coding evidence after applying the non-N flank rule. `MIXED` preserves multiple types of disruption. An unanchored record keeps its counts.
- `NO_PROJECTION`, `UNSUPPORTED_PROJECTION` and `CHAIN_NOT_FOUND` preserve unavailable evidence explicitly. Missing counts stay absent.
- An empty query gap is compatible with a true deletion and with assembly collapse. Identical assembled sequences cannot distinguish those explanations. Gene loss requires further biological evidence. Check alternative loci, assembly quality and independent reads before interpreting a candidate.

## Validation

**One benchmark asks one question.** Does the same synthetic transcript preserve its expected spanning interval and gap decision when its neighbors, strand or query gap change? We used 500 seeded layouts × two query orientations × two gap widths × two batching modes.

| Outcome across the same 4,000 constructed cases | [Upstream 2.0.12](https://github.com/hillerlab/TOGA2/commit/942b45ca9ebcacbff931b34011f0b82192a67523) | This checkout |
|---|---:|---:|
| Expected interval and gap decision | 1,000 | 4,000 |
| Spanning chain missed | 2,000 | 0 |
| Wrong gap decision after extraction | 1,000 | 0 |

The benchmark runs the compiled subchain splitter, Python mapper and gap check. The extractor models a build of `twoBitToFa` that returned an entire sequence for equal endpoints. We deliberately selected failure-prone cases. These results measure preprocessing behavior on those cases only. They cannot estimate biological accuracy, sensitivity or a false-positive rate.

| Additional check | Coverage |
|---|---|
| Native rejection paths | 32 short and oversized cases across both strands, batch modes, rejection routes and sequence types |
| N runs across read windows | 8 cases at and below threshold, including runs spanning three windows |
| Interval audit | 20,000 seeded coordinate checks across 10 scenarios and two orientations |
| CDS accounting | 2,000 partitions compared with a position-by-position oracle |
| File formats | Generated 2bit query, BED12, gzip chain, TOGA2 summary and duplicate manifest entry |
| SDK | JSON validation, alternative projections, offline demo, overwrite protection and process arguments |

### Reproduce the checks

From this checkout, run the read-only suite with Python 3.10 or later. The SDK development build uses Node 22 and npm.

```sh
python3 -m pip install py2bit==1.0.2
python3 tests/test_loss_context.py --seed 229 --draws 1000
python3 tests/test_review_losses.py
cd sdk
npm ci
npm test
```

After [building TOGA2](#installation), run these from the repository root with its environment active.

```sh
export PYTHONPATH="$PWD/src/python:$PWD/src/python/modules"
python tests/test_spanning_chain.py
python tests/simulate_spanning_chain.py --seed 229 --layouts 500
```

For the baseline, run the same simulation file by absolute path with `PYTHONPATH` pointing to the corresponding directories of a separately built upstream checkout at `942b45ca9ebcacbff931b34011f0b82192a67523`. The command exits nonzero on a mismatch. Compare its JSON with the patched result. The additional short and oversized regression cases are separate tests.

## Provenance

Created independently by [futurehelp](https://github.com/futurehelp). The [Hiller Lab](https://github.com/hillerlab) developed TOGA2. This repository retains the upstream history and [MIT license](LICENSE). The SDK has its own version line. This is an independent project without implied endorsement. Please cite the upstream work when using TOGA2.

Private inputs, study-specific identifiers and research reports belong outside version control. HTML and JSON contain the identifiers supplied to the review. Inspect those files before sharing them.

---

## Original TOGA2 documentation

The following installation and pipeline instructions come from the upstream release.

<p align="center">
  <p align="center">
    <img width=200 align="center" src="./wiki/LOGO_TOGA2.png" >
  </p>

  <p align="center">
    <img width=200 align="center" src="./wiki/hillerlab.png" >
  </p>

  <span>
    <h1 align="center">
        TOGA2
    </h1>
  </span>

  <p align="center">
    <a href="https://github.com/hillerlab/TOGA2" reference="_blank">
      <img alt="GitHub License" src="https://img.shields.io/github/license/hillerlab/TOGA2?color=blue">
    </a>
  </p>

  <p align="center">
    <samp>
        <span> TOGA2: A faster, more versatile successor of Tool to infer Orthologs from Genome Alignments </span>
        <br>
        <span> The Hiller Lab at the Senckenberg Research Institute </span>
        <br>
        <br>
        <a href="https://github.com/hillerlab/TOGA2/wiki">docs</a> .
        <a href="https://github.com/hillerlab/TOGA2?tab=readme-ov-file#Installation">install</a> .
        <a href ="https://www.biorxiv.org/content/10.64898/2026.06.30.735536v1">preprint</a> .
        <a href="https://hillerlab.com/">us</a> 
    </samp>
  </p>

</p>

---

## Changelog
### v2.0.12
* `run` mode:
    * CESAR2 memory calculation formula now matches improved CESAR2 memory handling from commit `b56c4c5`


For the full list of code changes, see [changelog.md](https://github.com/hillerlab/TOGA2/blob/main/assets/changelog/changelog.md) .

## Installation

### from Github
TOGA2 Makefile provided in this repository contains directives for code compilation, third party software installation, Python package download, and model training. 
```bash
git clone --recurse-submodules https://github.com/hillerlab/TOGA2
cd TOGA2
make
```
>[!IMPORTANT]
> Executing the Makefile <u>will not</u> install Nextflow and Cargo on your machine.

Since the Make directive also installs Python packages globally, you might want to create a dedicated virtual environment beforehand (Python version 3.13 or higher): 
```bash
git clone --recurse-submodules https://github.com/hillerlab/TOGA2
cd TOGA2
python3 -m venv toga2
source toga2/bin/activate
make
```

### from Github + Conda
As an alternative to Python virtual environment, you can also use Conda for environment creation. TOGA2 comes with a Conda configuration file which creates an environment with Python, Cargo, and Nextflow:
```bash
git clone --recurse-submodules https://github.com/hillerlab/TOGA2
cd TOGA2
conda env create -f assets/venv/conda.yaml
conda activate toga2
make
```

### via Apptainer
Container image definition file for Apptainer is provided with TOGA2 under `supply/containers/apptainer.def`. To build the container, make sure you have Apptainer installed, then run the following commands:
```bash
git clone --recurse-submodules https://github.com/hillerlab/TOGA2
TMPDIR=${tmp_dir} apptainer build ${container.sif} supply/apptainer.def
```
where:
* `${tmp_dir}` is the path to the directory to store Nextflow temporary files in;
* `${container.sif}` is the path to save the resulting image to.

The resulting container has `toga2.py` as an entry point. If you run the following or similar command:
```bash
TMPDIR=${tmp_dir} apptainer run --bind ${bound_dir1},${bound_dir2} ${container.sif} toga2.py
```
you should see the TOGA2 start menu.

>[!NOTE]
> The image provided in `supply/` directory contains the latest TOGA2 release, third-party software used for input preparation and TOGA2 annotation, and Nextflow for parallel process management. The container, however, does <ins>not</ins> contain any Nextflow-compatible parallel job executor. To set up your container for batch manager compatibility, see README at `supply/containers` and example recipe at `supply/containters/apptainer_slurm.def`

---

## Running TOGA2
If activated without additional arguments (`toga2.py`), the following start screen is displayed in the user's terminal:
```
Usage: toga2.py [OPTIONS] COMMAND [ARGS]...

  MMP""MM""YMM   .g8""8q.     .g8"""bgd      db          `7MMF'`7MMF'
  P'   MM   `7 .dP'    `YM. .dP'     `M     ;MM:           MM    MM  
       MM     dM'      `MM dM'       `     ,V^MM.          MM    MM  
       MM     MM        MM MM             ,M  `MM          MM    MM  
       MM     MM.      ,MP MM.    `7MMF'  AbmmmqMA         MM    MM  
       MM     `Mb.    ,dP' `Mb.     MM   A'     VML        MM    MM  
     .JMML.     `"bmmd"'     `"bmmmdPY .AMA.   .AMMA.    .JMML..JMML.

  TOGA2 - Tool for Ortholog Inference from Genome Alignment

Options:
  -V, --version      Show the version and exit.
  -help, -h, --help  Show this message and exit.

Commands:
  cookbook            List example commands for 'run' mode
  from-config         Run TOGA2 pipeline with a configuration file
  integrate           Prepare an integrated TOGA2 annotation  by combining annotation with different references
  merge               Merge complementing TOGA2 results for the same reference and query
  postoga             Run postprocessing analysis with Postoga
  prepare-input       Prepare reference annotation files for TOGA2 input
  run                 Run TOGA2 pipeline with command line arguments
  sequence-alignment  Align orthologous sequences from multiple TOGA2 results
  spliceai            Generate SpliceAI predictions for query assembly
  test                Test TOGA2 with companion dataset
```
Except for `toga2.py test`, invoking any of the listed commands without arguments also displays the help message. You can also invoke help message for TOGA2 or any of its commands with `--help/-h` option.

---

## Test run
To ensure that TOGA2 was installed properly, run the following command:

```bash
toga2.py test
```
Provided the successful installation, you will see the TOGA2 execution log printed to stdout, with the results stored at TOGA2/sample_output.
>[!NOTE]
> If you are running TOGA2 from Apptainer, you might have to provide a custom output directory with `--output/-o` option to bypass the read-only container configuration:
```
apptainer run --bind ${bound_dir1},${bound_dir2} --env NXF_HOME="${TMPDIR}/.nextflow" ${container.sif} toga2.py test -o ${output_dir}
```
>See `supply/containers/README.md` for more info.

