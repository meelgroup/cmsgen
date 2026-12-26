"use strict";

const EXAMPLES = {
    "Small formula": () => `c 5 solutions, each should appear about equally often
p cnf 3 2
1 2 0
-1 -2 -3 0
`,
    "Weighted variables": () => `c variable 1 is true in 10% of the samples, variable 2 in 80%
p cnf 3 1
w 1 0.1
w 2 0.8
3 0
`,
    "Graph colouring": () => cycleColouring(5, 3),
    "XOR constraints": () => `c 4 variables, 2 XORs: 4 solutions
p cnf 4 2
x1 2 3 0
x2 3 4 0
`,
    "Random 3-SAT": () => random3Sat(60, 180),
    "Unsatisfiable": () => `p cnf 2 4
1 2 0
-1 2 0
1 -2 0
-1 -2 0
`,
};

function cycleColouring(nodes, colours) {
    const v = (node, colour) => node * colours + colour + 1;
    const clauses = [];
    for (let n = 0; n < nodes; n++) {
        const all = [...Array(colours).keys()];
        clauses.push(all.map((c) => v(n, c)));
        for (const c of all) {
            for (const d of all) if (d > c) clauses.push([-v(n, c), -v(n, d)]);
            clauses.push([-v(n, c), -v((n + 1) % nodes, c)]);
        }
    }
    return `c The ways to colour a cycle of ${nodes} nodes with ${colours} colours, neighbours differing.
c Node n (from 0) has colour c (from 0) if variable ${colours}n + c + 1 is true. There are 30 solutions.
p cnf ${nodes * colours} ${clauses.length}
${clauses.map((c) => c.join(" ") + " 0").join("\n")}
`;
}

// Satisfiable by construction: every clause agrees with a hidden assignment
function random3Sat(vars, clauses) {
    const hidden = Array.from({ length: vars }, () => Math.random() < 0.5);
    const out = [`c Random 3-SAT with a hidden solution`, `p cnf ${vars} ${clauses}`];
    while (out.length < clauses + 2) {
        const chosen = new Set();
        while (chosen.size < 3) chosen.add(Math.floor(Math.random() * vars));
        const lits = [...chosen].map((v) => [v, Math.random() < 0.5]);
        if (lits.some(([v, sign]) => hidden[v] === sign)) {
            out.push(lits.map(([v, sign]) => (sign ? v + 1 : -v - 1)).join(" ") + " 0");
        }
    }
    return out.join("\n") + "\n";
}

const $ = (id) => document.getElementById(id);
const tabs = [...document.querySelectorAll("[role=tab]")];
const MAX_SHOWN = 400000;  // characters; Copy and Download always give everything
const MAX_ROWS = 500;

const emptyResult = () => ({ samples: "", log: "", distinct: [], variables: [], total: 0 });
let result = emptyResult();
let state = "idle";  // idle, running, done, unsat, stopped, failed
let active = "distinct";
let worker = null;
let runTimer = null;
let started = 0;

function analyse(samples) {
    const counts = new Map();
    for (const line of samples.split("\n")) {
        const s = line.trim().replace(/ ?0$/, "");
        if (line.trim()) counts.set(s, (counts.get(s) ?? 0) + 1);
    }
    let total = 0;
    const trues = new Map();
    for (const [s, count] of counts) {
        total += count;
        for (const lit of s.split(" ").filter(Boolean).map(Number)) {
            const v = Math.abs(lit);
            trues.set(v, (trues.get(v) ?? 0) + (lit > 0 ? count : 0));
        }
    }
    return {
        total,
        distinct: [...counts].sort((a, b) => b[1] - a[1]),
        variables: [...trues].sort((a, b) => a[0] - b[0]),
    };
}

function el(tag, { cls, text } = {}, ...children) {
    const e = document.createElement(tag);
    if (cls) e.className = cls;
    if (text !== undefined) e.textContent = text;
    e.append(...children);
    return e;
}

const note = (text) => el("p", { cls: "note", text });
const percent = (count) => (100 * count / result.total).toFixed(1) + "%";

function bar(fraction) {
    const fill = el("span", { cls: "fill" });
    fill.style.width = 100 * fraction + "%";
    return el("span", { cls: "track" }, fill);
}

function table(headers, rows) {
    const head = el("tr", {}, ...headers.map((text) => el("th", { text })));
    return el("table", {}, el("thead", {}, head), el("tbody", {}, ...rows));
}

function distinctView() {
    const most = result.distinct[0][1];
    const rows = result.distinct.slice(0, MAX_ROWS).map(([sample, count]) => {
        const lits = sample.split(" ").map((l) => el("span", { cls: l.startsWith("-") ? "neg" : "", text: l + " " }));
        return el("tr", {},
            el("td", { cls: "num", text: count }), el("td", { cls: "num", text: percent(count) }),
            el("td", {}, bar(count / most)), el("td", {}, ...lits));
    });
    const n = result.distinct.length;
    const shown = n > MAX_ROWS ? ` The ${MAX_ROWS} most frequent are shown.` : "";
    return [note(`${n} distinct solution${n === 1 ? "" : "s"} in ${result.total} samples.${shown}`),
        table(["Count", "Share", "", "Solution"], rows)];
}

function variablesView() {
    const rows = result.variables.slice(0, MAX_ROWS).map(([v, count]) => el("tr", {},
        el("td", { cls: "num", text: v }), el("td", { cls: "num", text: percent(count) }),
        el("td", {}, bar(count / result.total))));
    const n = result.variables.length;
    const shown = n > MAX_ROWS ? ` The first ${MAX_ROWS} of ${n} are shown.` : "";
    return [note(`How often each variable is true.${shown}`), table(["Variable", "True", ""], rows)];
}

function textView(text, fromEnd) {
    if (text.length <= MAX_SHOWN) return [text];
    return [note(`Only the ${fromEnd ? "last" : "first"} ${MAX_SHOWN / 1000} kB are shown. Download has everything.`),
        fromEnd ? text.slice(-MAX_SHOWN) : text.slice(0, MAX_SHOWN)];
}

function content() {
    if (active === "log" && result.log) return textView(result.log, true);
    if (active !== "log" && result.total) {
        if (active === "samples") return textView(result.samples, false);
        return active === "distinct" ? distinctView() : variablesView();
    }
    return [note({
        idle: "Press Run to sample solutions.",
        running: active === "log" ? "Starting…" : "Running… progress is in the Log tab.",
        done: "This run produced no output here.",
        unsat: "The formula has no solution, so there is nothing to sample.",
        stopped: "Stopped before the run finished.",
        failed: "CMSGen reported an error. See the Log tab.",
    }[state])];
}

function exportText(tab) {
    if (tab === "distinct") return result.distinct.map(([s, n]) => `${n}\t${s} 0\n`).join("");
    if (tab === "variables") return result.variables.map(([v, n]) => `${v}\t${n / result.total}\n`).join("");
    return result[tab];
}

function render() {
    const view = $("view");
    const follow = active === "log" && view.scrollTop + view.clientHeight >= view.scrollHeight - 30;
    view.replaceChildren(...content());
    if (follow) view.scrollTop = view.scrollHeight;
    for (const t of tabs) {
        const on = t.dataset.tab === active;
        t.setAttribute("aria-selected", on);
        t.tabIndex = on ? 0 : -1;
    }
    view.setAttribute("aria-labelledby", "tab-" + active);
    $("copy").disabled = $("download").disabled = active === "log" ? !result.log : !result.total;
}

function show(tab) {
    active = tab;
    render();
    $("view").scrollTop = tab === "log" ? $("view").scrollHeight : 0;
}

function setStatus(text, cls = "") {
    $("status").textContent = text;
    $("status").className = cls;
}

const elapsed = () => ((performance.now() - started) / 1000).toFixed(1) + " s";

function finish(newState, status, cls) {
    clearInterval(runTimer);
    state = newState;
    $("run").disabled = false;
    $("stop").disabled = true;
    setStatus(status, cls);
    worker.terminate();
    worker = null;
    if (newState === "failed") show("log");
    else render();
    if (newState !== "failed") prepareWorker();
}

function prepareWorker() {
    worker = new Worker("worker.js");
    worker.onmessage = onWorkerMessage;
    worker.onerror = (e) => {
        e.preventDefault();
        couldNotRun(e.message || "could not load worker.js");
    };
}

function couldNotRun(text) {
    result.log += "ERROR: " + text + "\n";
    finish("failed", "Could not run", "bad");
}

let renderQueued = false;
function renderLogSoon() {
    if (renderQueued) return;
    renderQueued = true;
    setTimeout(() => {
        renderQueued = false;
        if (active === "log") render();
    }, 150);
}

function onWorkerMessage({ data }) {
    if (data.type === "failed") return couldNotRun(data.text);
    if (data.type === "log") {
        result.log += data.text;
        return renderLogSoon();
    }
    const time = elapsed();
    // SAT competition exit codes: 10 is satisfiable, 20 is unsatisfiable
    if (data.code === 10) {
        result.samples = data.samples;
        Object.assign(result, analyse(data.samples));
        finish("done", `${result.total} sample${result.total === 1 ? "" : "s"}, ${time}`, "good");
    } else if (data.code === 20) {
        finish("unsat", `Unsatisfiable, ${time}`, "bad");
    } else {
        finish("failed", `Failed after ${time}`, "bad");
    }
}

function run() {
    if (state === "running") return;
    const input = $("input").value;
    if (!input.trim()) {
        setStatus("Enter a formula first", "bad");
        $("input").focus();
        return;
    }
    for (const field of [$("samples"), $("seed")]) {
        if (!field.value || !field.reportValidity()) {
            field.focus();
            setStatus(`Enter a number from ${field.min} to ${field.max}`, "bad");
            return;
        }
    }
    result = emptyResult();
    state = "running";
    started = performance.now();
    $("run").disabled = true;
    $("stop").disabled = false;
    setStatus("Running…");
    runTimer = setInterval(() => setStatus("Running, " + elapsed()), 100);
    if (!worker) prepareWorker();
    worker.postMessage({
        input: input.endsWith("\n") ? input : input + "\n",
        args: ["--samples", $("samples").value, "--seed", $("seed").value],
    });
    render();
}

function pickExample(name) {
    $("input").value = EXAMPLES[name]();
    $("input").scrollTop = 0;
}

for (const name of Object.keys(EXAMPLES)) $("example").add(new Option(name));
$("example").addEventListener("change", (e) => pickExample(e.target.value));

$("run").addEventListener("click", run);
$("stop").addEventListener("click", () => finish("stopped", "Stopped after " + elapsed()));
document.addEventListener("keydown", (e) => {
    if (e.key === "Enter" && (e.ctrlKey || e.metaKey)) {
        e.preventDefault();
        run();
    }
});

tabs.forEach((t, i) => {
    t.addEventListener("click", () => show(t.dataset.tab));
    t.addEventListener("keydown", (e) => {
        const step = { ArrowRight: 1, ArrowLeft: -1 }[e.key];
        if (!step) return;
        const next = tabs[(i + step + tabs.length) % tabs.length];
        show(next.dataset.tab);
        next.focus();
    });
});

$("open").addEventListener("click", () => $("file").click());
$("file").addEventListener("change", async (e) => {
    const f = e.target.files[0];
    if (f) $("input").value = await f.text();
    e.target.value = "";
});

$("copy").addEventListener("click", async () => {
    try {
        await navigator.clipboard.writeText(exportText(active));
        $("copy").textContent = "Copied";
    } catch {
        $("copy").textContent = "Copy failed";
    }
    setTimeout(() => { $("copy").textContent = "Copy"; }, 1200);
});

$("download").addEventListener("click", () => {
    const names = { distinct: "distribution.tsv", variables: "variables.tsv", samples: "samples.out", log: "cmsgen.log" };
    const a = document.createElement("a");
    a.href = URL.createObjectURL(new Blob([exportText(active)], { type: "text/plain" }));
    a.download = names[active];
    a.click();
    setTimeout(() => URL.revokeObjectURL(a.href), 1000);
});

pickExample(Object.keys(EXAMPLES)[0]);
prepareWorker();
render();
