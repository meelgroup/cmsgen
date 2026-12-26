// The wasm build under node. Usage: node --test tests/wasm/cli.test.mjs
import test from "node:test";
import assert from "node:assert/strict";
import { cmsgen, sample } from "./cmsgen.mjs";
import { distinct } from "./cnf.mjs";

const share = (samples, lit) => samples.filter((s) => s.has(lit)).length / samples.length;

function assertBetween(x, low, high) {
    assert.ok(x >= low && x <= high, `${x} is not in [${low}, ${high}]`);
}

test("finds every solution, roughly equally often", async () => {
    const samples = await sample("p cnf 3 2\n1 2 0\n-1 -2 -3 0\n", 2000);
    const counts = new Map();
    for (const s of samples) counts.set([...s].join(" "), (counts.get([...s].join(" ")) ?? 0) + 1);
    assert.equal(counts.size, 5);
    for (const n of counts.values()) assertBetween(n / 2000, 0.1, 0.3);
});

test("weights", async () => {
    const samples = await sample("p cnf 3 1\nw 1 0.1\nw 2 0.8\n3 0\n", 2000);
    assertBetween(share(samples, 1), 0.06, 0.14);
    assertBetween(share(samples, 2), 0.75, 0.85);
    assert.equal(share(samples, 3), 1);
});

test("weights are read exactly", async () => {
    for (const [weight, low, high] of [["0.05", 0.02, 0.08], ["0.005", 0, 0.02], ["0.50", 0.45, 0.55],
        ["0.125", 0.09, 0.16], ["1.0", 1, 1], ["1", 1, 1], ["5e-2", 0.02, 0.08], ["0.0", 0, 0], ["0", 0, 0]]) {
        assertBetween(share(await sample(`p cnf 2 1\nw 1 ${weight}\n2 0\n`, 2000), 1), low, high);
    }
});

test("XOR constraints", async () => {
    assert.equal(distinct(await sample("p cnf 4 2\nx1 2 3 0\nx2 3 4 0\n", 300)), 4);
});

test("the seed determines the samples", async () => {
    const cnf = "p cnf 20 2\n1 2 3 0\n-4 5 6 0\n";
    const text = async (seed) => (await sample(cnf, 20, seed)).map((s) => [...s].join(" ")).join("\n");
    assert.equal(await text(1), await text(1));
    assert.notEqual(await text(1), await text(2));
});

test("unsatisfiable", async () => {
    const { code, out } = await cmsgen("p cnf 1 2\n1 0\n-1 0\n");
    assert.equal(code, 20);
    assert.equal(out, "");
});

test("bad input and bad options are reported", async () => {
    for (const [cnf, args, message] of [
        ["1 2 0\n", [], /header .* never found/],
        ["p cnf 1 1\n5 0\n", [], /larger than the header/],
        ["p cnf 1 1\nw 1 0.x\n1 0\n", [], /weight is incorrect/],
        ["p cnf 1 1\nw 1 1.5\n1 0\n", [], /must be between 0 and 1/],
        ["p cnf 1 1\n1 0\n", ["--nonsense"], /nonsense/],
    ]) {
        const { code, log } = await cmsgen(cnf, args);
        assert.ok(![0, 10, 20].includes(code), `exit code ${code}`);
        assert.match(log, message);
    }
});
