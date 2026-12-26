import assert from "node:assert/strict";
import { createRequire } from "node:module";
import { parseSamples, violated } from "./cnf.mjs";

const createCMSGen = createRequire(import.meta.url)("../../html/cmsgen.js");

export async function cmsgen(cnf, args = []) {
    let log = "";
    const print = (s) => { log += s + "\n"; };
    const m = await createCMSGen({ print, printErr: print });
    m.FS.writeFile("/in.cnf", cnf);
    const code = m.callMain([...args, "--samplefile", "/out", "/in.cnf"]);
    process.exitCode = undefined;  // Emscripten sets it to code
    const out = m.FS.analyzePath("/out").exists ? m.FS.readFile("/out", { encoding: "utf8" }) : "";
    return { code, log, out };
}

export async function sample(cnf, n, seed = 1) {
    const { code, log, out } = await cmsgen(cnf, ["--samples", String(n), "--seed", String(seed)]);
    assert.equal(code, 10, log);
    const samples = parseSamples(out);
    assert.equal(samples.length, n);
    for (const s of samples) assert.deepEqual(violated(cnf, s), []);
    return samples;
}
