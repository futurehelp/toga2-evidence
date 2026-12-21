import test from "node:test";
import assert from "node:assert/strict";
import { mkdtemp, readFile, rm } from "node:fs/promises";
import { tmpdir } from "node:os";
import { join } from "node:path";
import { once } from "node:events";
import { demo, reviewLoci, runToga2 } from "../src/node.js";
import { summarize } from "../src/index.js";

test("offline demo has six distinct cases, protects existing HTML", async () => {
  const dir = await mkdtemp(join(tmpdir(), "evidence-test-"));
  try {
    const html = join(dir, "test.html");
    const result = await demo({ html });
    assert.equal(result.synthetic, true);
    assert.equal(summarize(result).unanchored, 1);
    assert.equal(new Set(result.records.map(r => r.reason)).size, 6);
    assert.match(await readFile(html, "utf8"), /TOGA2 Evidence/);
    await assert.rejects(demo({ html }), { code: "EEXIST" });
  } finally {
    await rm(dir, { recursive: true, force: true });
  }
});

test("invalid manifest fields are rejected before launching Python", async () => {
  await assert.rejects(reviewLoci([]), /at least one/);
  await assert.rejects(reviewLoci([{ sample: "two\nlines", summary: "file",
    bed: "file", chain: "file", query2bit: "file", left: "a", target: "b", right: "c" }]),
    /single-line/);
});

test("native launcher passes literal arguments without shell expansion", async () => {
  const child = runToga2(["-e", "process.exit(process.argv[1] === '$HOME *' ? 0 : 2)", "$HOME *"],
    { executable: process.execPath });
  assert.equal((await once(child, "close"))[0], 0);
});
