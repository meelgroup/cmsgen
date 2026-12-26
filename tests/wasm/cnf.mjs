export function parseSamples(text) {
    return text.split("\n").filter((l) => l.trim()).map((l) => {
        const lits = l.trim().split(/\s+/).map(Number);
        if (lits.pop() !== 0) throw new Error("sample does not end in 0: " + l);
        return new Set(lits);
    });
}

export const distinct = (samples) => new Set(samples.map((s) => [...s].join(" "))).size;

// The clauses and XORs of a DIMACS CNF that the sample does not satisfy
export function violated(cnf, sample) {
    return cnf.split("\n").filter((l) => /^(-?\d|x)/.test(l)).filter((l) => {
        const lits = l.replace(/^x/, "").trim().split(/\s+/).map(Number).slice(0, -1);
        const sat = lits.filter((lit) => sample.has(lit)).length;
        return l.startsWith("x") ? sat % 2 === 0 : sat === 0;
    });
}
