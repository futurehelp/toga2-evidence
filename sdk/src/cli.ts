#!/usr/bin/env node
import { parseArgs } from "node:util";
import { demo, reviewManifest } from "./node.js";

const help = `TOGA2 Evidence
  toga2-evidence --demo [--html example.html]
  toga2-evidence --manifest runs.tsv [--html report.html]
                 [--min-fraction 0.5] [--min-bp 30] [--python python3]

JSON goes to standard output. Existing HTML files are never overwritten.
Only real manifests require Python 3.10+ with py2bit.`;

try {
  const { values } = parseArgs({
    options: {
      help: { type: "boolean", short: "h" },
      demo: { type: "boolean" },
      manifest: { type: "string" },
      html: { type: "string" },
      python: { type: "string" },
      "min-fraction": { type: "string" },
      "min-bp": { type: "string" },
    },
  });
  if (values.help) console.log(help);
  else {
    if (Boolean(values.demo) === Boolean(values.manifest)) throw new Error(help);
    if (values.demo && (values.python || values["min-fraction"] || values["min-bp"])) {
      throw new Error("The packaged demo uses fixed thresholds.");
    }
    const report = values.demo ? await demo({ html: values.html }) :
      await reviewManifest(values.manifest!, {
        html: values.html, python: values.python,
        minFraction: Number(values["min-fraction"] ?? 0.5), minBp: Number(values["min-bp"] ?? 30),
      });
    console.log(JSON.stringify(report, null, 2));
  }
} catch (err) {
  console.error(err instanceof Error ? err.message : String(err));
  process.exitCode = 1;
}
