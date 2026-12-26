// One worker per run: Stop is terminate().
importScripts("cmsgen.js");

let lines = [];
let lastFlush = 0;

function flush() {
    if (lines.length) postMessage({ type: "log", text: lines.join("\n") + "\n" });
    lines = [];
    lastFlush = performance.now();
}

function print(line) {
    lines.push(line);
    if (performance.now() - lastFlush > 60) flush();
}

const ready = createCMSGen({ print, printErr: print });
ready.catch((e) => postMessage({ type: "failed", text: String(e) }));

onmessage = async ({ data }) => {
    const m = await ready;
    m.FS.writeFile("/in.cnf", data.input);
    let code = -1;
    try {
        code = m.callMain([...data.args, "--samplefile", "/samples.out", "/in.cnf"]);
    } catch (e) {
        print("ERROR: " + e);
    }
    flush();
    const samples = m.FS.analyzePath("/samples.out").exists ? m.FS.readFile("/samples.out", { encoding: "utf8" }) : "";
    postMessage({ type: "done", code, samples });
};
