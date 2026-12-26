// Formulas big enough to restart and simplify. Usage: node --test tests/wasm/random3sat.test.mjs
import test from "node:test";
import assert from "node:assert/strict";
import { sample } from "./cmsgen.mjs";
import { distinct } from "./cnf.mjs";

function random3Sat(vars, clauses) {
    let x = 12345;
    const rnd = (n) => (x = (x * 48271) % 2147483647) % n;
    const lines = [`p cnf ${vars} ${clauses}`];
    while (lines.length <= clauses) {
        const vs = new Set();
        while (vs.size < 3) vs.add(rnd(vars) + 1);
        // hidden solution: odd variables true, even ones false
        const lits = [...vs].map((v) => (rnd(2) ? v : -v));
        if (lits.some((l) => (l > 0) === (Math.abs(l) % 2 === 1))) lines.push(lits.join(" ") + " 0");
    }
    return lines.join("\n") + "\n";
}

for (const [vars, clauses, n] of [[200, 700, 50], [600, 2100, 50], [1000, 3500, 10], [3000, 9000, 50]]) {
    test(`${vars} variables, ${clauses} clauses`, async () => {
        assert.ok(distinct(await sample(random3Sat(vars, clauses), n)) > 0.8 * n);
    });
}
