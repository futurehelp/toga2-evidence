import { execFileSync } from "node:child_process";
import { copyFileSync, mkdirSync, mkdtempSync, rmSync, writeFileSync } from "node:fs";
import { tmpdir } from "node:os";
import { join } from "node:path";

// Use the same Python modules for CLI, SDK and source checkouts.
mkdirSync("build/python", { recursive: true });
mkdirSync("build/demo", { recursive: true });
copyFileSync("../LICENSE", "LICENSE");
for (const file of ["audit_loss_context.py", "evidence_html.py", "review_losses.py"]) {
  copyFileSync(join("../src/python/utils", file), join("build/python", file));
}
const dir = mkdtempSync(join(tmpdir(), "toga2-demo-"));
try {
  const path = join(dir, "demo.html");
  const json = execFileSync(process.env.PYTHON ?? "python3",
    ["-B", "build/python/review_losses.py", "--demo", "--html", path]);
  writeFileSync("build/demo/demo.json", json);
  copyFileSync(path, "build/demo/demo.html");
} finally {
  rmSync(dir, { recursive: true, force: true });
}
