// The page in headless Chrome ($CHROME, else google-chrome). Usage: node --test tests/wasm/page.test.mjs
// Set PAGE_URL to test a deployed page instead of html/.
import test from "node:test";
import assert from "node:assert/strict";
import fs from "node:fs";
import http from "node:http";
import os from "node:os";
import path from "node:path";
import { spawn, spawnSync } from "node:child_process";
import { distinct, parseSamples, violated } from "./cnf.mjs";

const HTML = path.resolve(import.meta.dirname, "../../html");
const TYPES = { ".html": "text/html", ".js": "text/javascript", ".css": "text/css", ".wasm": "application/wasm" };
const CHROME = process.env.CHROME ??
    ["google-chrome", "google-chrome-stable"].find((c) => !spawnSync(c, ["--version"]).error);

let server, chrome, profile, ws;
const pending = new Map();
const errors = [];
let lastId = 0;

function send(method, params = {}) {
    return new Promise((resolve) => {
        pending.set(++lastId, resolve);
        ws.send(JSON.stringify({ id: lastId, method, params }));
    });
}

async function page(expression) {
    const { result, error } = await send("Runtime.evaluate", { expression, awaitPromise: true, returnByValue: true });
    if (error || result.exceptionDetails) throw new Error(JSON.stringify(error ?? result.exceptionDetails));
    return result.result.value;
}

async function waitFor(expression, seconds = 60) {
    const end = Date.now() + seconds * 1000;
    while (!(await page(expression))) {
        if (Date.now() > end) throw new Error("timed out waiting for " + expression);
        await new Promise((r) => setTimeout(r, 50));
    }
}

test.before(async () => {
    let url = process.env.PAGE_URL;
    if (!url) {
        server = http.createServer((req, res) => {
            const file = path.join(HTML, path.basename(req.url) || "index.html");
            if (!fs.existsSync(file)) return res.writeHead(404).end();
            res.writeHead(200, { "Content-Type": TYPES[path.extname(file)] });
            res.end(fs.readFileSync(file));
        });
        await new Promise((r) => server.listen(0, "127.0.0.1", r));
        url = `http://127.0.0.1:${server.address().port}/`;
    }
    profile = fs.mkdtempSync(path.join(os.tmpdir(), "cmsgen-chrome-"));
    chrome = spawn(CHROME, ["--headless=new", "--remote-debugging-port=0", "--no-first-run",
        "--user-data-dir=" + profile, "about:blank"], { stdio: ["ignore", "ignore", "pipe"] });
    const port = await new Promise((resolve, reject) => {
        let err = "";
        chrome.stderr.on("data", (d) => {
            err += d;
            const m = err.match(/ws:\/\/127\.0\.0\.1:(\d+)/);
            if (m) resolve(m[1]);
        });
        chrome.on("error", reject);
        chrome.on("exit", () => reject(new Error("Chrome exited: " + err)));
    });
    const targets = await (await fetch(`http://127.0.0.1:${port}/json`)).json();
    ws = new WebSocket(targets.find((t) => t.type === "page").webSocketDebuggerUrl);
    await new Promise((r) => { ws.onopen = r; });
    ws.onmessage = ({ data }) => {
        const m = JSON.parse(data);
        if (m.id) {
            pending.get(m.id)(m);
            pending.delete(m.id);
        } else if (m.method === "Runtime.exceptionThrown" ||
                   (m.method === "Log.entryAdded" && m.params.entry.level === "error")) {
            errors.push(JSON.stringify(m.params));
        }
    };
    await send("Runtime.enable");
    await send("Log.enable");
    await send("Page.enable");
    await send("Page.navigate", { url });
    await waitFor(`document.readyState === "complete" && location.href !== "about:blank"`);
});

test.after(async () => {
    ws?.close();
    if (chrome && chrome.exitCode === null) {
        const gone = new Promise((r) => chrome.once("exit", r));
        chrome.kill();
        await gone;
    }
    server?.close();
    if (profile) fs.rmSync(profile, { recursive: true, force: true, maxRetries: 10, retryDelay: 200 });
});

async function start({ example, input, samples = 300, seed = 1 }) {
    if (example) {
        await page(`$("example").value = ${JSON.stringify(example)}; $("example").dispatchEvent(new Event("change"))`);
        assert.equal(await page(`$("example").value`), example);
    }
    if (input !== undefined) await page(`$("input").value = ${JSON.stringify(input)}`);
    await page(`show("distinct"); $("samples").value = ${samples}; $("seed").value = ${seed}; $("run").click()`);
}

async function run(options) {
    await start(options);
    await waitFor(`state !== "running"`);
    return JSON.parse(await page(`JSON.stringify({ state, active, samples: result.samples, log: result.log,
        status: $("status").textContent, view: $("view").innerText, input: $("input").value })`));
}

for (const [example, solutions] of [["Small formula", 5], ["Weighted variables", 4], ["Graph colouring", 30],
    ["XOR constraints", 4], ["Random 3-SAT", null]]) {
    test(`example: ${example}`, async () => {
        const r = await run({ example });
        assert.equal(r.state, "done", r.log);
        assert.match(r.status, /^300 samples/);
        const samples = parseSamples(r.samples);
        assert.equal(samples.length, 300);
        for (const s of samples) assert.deepEqual(violated(r.input, s), []);
        if (solutions) assert.equal(distinct(samples), solutions);
        assert.ok(r.view.includes(`${distinct(samples)} distinct solutions in 300 samples`), r.view);
    });
}

test("the Variables tab shows how often each variable is true", async () => {
    const r = await run({ example: "Weighted variables" });
    const samples = parseSamples(r.samples);
    await page(`document.querySelector("[data-tab=variables]").click()`);
    const cells = JSON.parse(await page(`JSON.stringify([...document.querySelectorAll("#view tbody tr")]
        .map((tr) => [tr.cells[0].textContent, tr.cells[1].textContent]))`));
    assert.deepEqual(cells, [1, 2, 3].map((v) =>
        [String(v), (100 * samples.filter((s) => s.has(v)).length / 300).toFixed(1) + "%"]));
});

test("example: Unsatisfiable", async () => {
    const r = await run({ example: "Unsatisfiable" });
    assert.equal(r.state, "unsat");
    assert.match(r.view, /no solution/);
});

test("bad input shows the error, and the next run works", async () => {
    const r = await run({ input: "p cnf 1 1\n5 0\n" });
    assert.equal(r.state, "failed");
    assert.equal(r.active, "log");
    assert.match(r.view, /larger than the header/);
    assert.equal((await run({ example: "Small formula" })).state, "done");
});

test("a sample count of 0 is refused", async () => {
    await start({ example: "Small formula", samples: 0 });
    assert.notEqual(await page("state"), "running");
    assert.match(await page(`$("status").textContent`), /^Enter a number/);
});

test("Stop ends a long run, and the next run works", async () => {
    await start({ example: "Random 3-SAT", samples: 1000000 });
    await waitFor(`result.log !== ""`);
    assert.equal(await page("state"), "running");
    await page(`$("stop").click()`);
    assert.equal(await page("state"), "stopped");
    assert.equal((await run({ example: "Small formula" })).state, "done");
});

test("no errors on the page", () => assert.deepEqual(errors, []));
