"use strict";

// Normalize a single frame to Cartesian Å before handing it to 3Dmol.js.
function parseStructure(text, filename = "") {
    const lines = text.replace(/^\uFEFF/, "").split(/\r\n?|\n/);
    const elements = new Set(("H He Li Be B C N O F Ne Na Mg Al Si P S Cl Ar K Ca Sc Ti V Cr Mn Fe Co Ni Cu Zn Ga Ge As Se Br Kr " +
        "Rb Sr Y Zr Nb Mo Tc Ru Rh Pd Ag Cd In Sn Sb Te I Xe Cs Ba La Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu Hf Ta W Re Os Ir Pt Au Hg Tl Pb Bi Po At Rn " +
        "Fr Ra Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr Rf Db Sg Bh Hs Mt Ds Rg Cn Nh Fl Mc Lv Ts Og").split(" "));
    function check(ok, message) {
        if (!ok) throw new Error(message);
    }
    function fields(i) {
        check(lines[i]?.trim(), "Missing data on line " + (i + 1));
        return lines[i].trim().split(/[!#]/)[0].trim().split(/\s+/);
    }
    function vector(tokens) {
        const v = tokens.slice(0, 3).map(Number);
        check(v.length === 3 && v.every(Number.isFinite), "Expected three finite coordinates.");
        return v;
    }
    function count(n) {
        check(Number.isInteger(n) && n > 0 && n <= 10000, "Open a structure with 1 to 10,000 atoms.");
    }
    const atoms = [];
    const flags = [];
    const counts = new Map();
    let cell = null, groups = null;
    function add(symbol, xyz) {
        check(elements.has(symbol), "Expected element symbols such as Si or Fe.");
        check(xyz.every(Number.isFinite), "Invalid atomic position.");
        counts.set(symbol, (counts.get(symbol) || 0) + 1);
        atoms.push([symbol, ...xyz]);
    }
    const namedVasp = /^(?:POSCAR|CONTCAR)(?:$|[._-])|\.(?:vasp|poscar|contcar)$/i.test(filename);
    if (!namedVasp && /^\s*\d+\s*$/.test(lines[0])) {
        const n = Number(lines[0]);
        count(n);
        const lattice = lines[1]?.match(/Lattice\s*=\s*"([^"]+)"/i);
        if (lattice) {
            const values = lattice[1].trim().split(/\s+/);
            check(values.length === 9, "Expected nine lattice components.");
            cell = [0, 3, 6].map(i => vector(values.slice(i)));
        }
        for (let i = 2; i < n + 2; i++) {
            const [symbol, ...rest] = fields(i);
            add(symbol, vector(rest));
        }
    } else {
        const factors = fields(1).map(Number);
        check([1, 3].includes(factors.length) && factors.every(Number.isFinite),
            "Expected POSCAR, CONTCAR or XYZ.");
        const raw = [2, 3, 4].map(i => vector(fields(i)));
        const [[a,b,c],[d,e,f],[g,h,k]] = raw;
        const volume = Math.abs(a*(e*k-f*h) - b*(d*k-f*g) + c*(d*h-e*g));
        check(volume > 0 && Number.isFinite(volume), "Invalid unit cell.");
        if (factors.length === 1 && factors[0] < 0) factors[0] = Math.cbrt(-factors[0] / volume);
        check(factors.every(x => x > 0), "Invalid cell scale.");
        const scale = v => v.map((x, i) => x * (factors[i] ?? factors[0]));
        cell = raw.map(scale);
        const symbols = fields(5), sizes = fields(6).map(Number);
        check(symbols.length === sizes.length && sizes.every(n => Number.isInteger(n) && n >= 0),
            "Use a POSCAR with element symbols and matching counts.");
        count(sizes.reduce((sum, n) => sum + n, 0));
        groups = {symbols, sizes};
        const selective = /^s/i.test(fields(7)[0]);
        let row = selective ? 8 : 7;
        const mode = fields(row++)[0];
        check(/^[dck]/i.test(mode), "Expected Direct or Cartesian coordinates.");
        symbols.forEach((symbol, i) => {
            for (let j = 0; j < sizes[i]; j++) {
                const tokens = fields(row++);
                const v = vector(tokens);
                if (selective) {
                    const axes = tokens.slice(3, 6).map(x => x.toUpperCase());
                    check(axes.length === 3 && axes.every(x => x === "T" || x === "F"),
                        "Expected three selective dynamics flags on line " + row);
                    flags.push(axes.join(""));
                }
                add(symbol, /^d/i.test(mode)
                    ? [0, 1, 2].map(axis => v.reduce((sum, x, m) => sum + x * cell[m][axis], 0))
                    : scale(v));
            }
        });
    }
    return {atoms, cell, counts, flags, groups, xyz: xyzFrame({atoms, cell})};
}

function xyzFrame({atoms, cell}) {
    const comment = cell ? 'Lattice="' + cell.flat().join(" ") + '"' : "Q-Robot";
    return [atoms.length, comment, ...atoms.map(a => a.join(" "))].join("\n");
}

function exportGeometry(frame) {
    const {atoms, cell, flags, groups} = frame;
    if (!groups && !flags.length) return {name:"structure.xyz", text:xyzFrame(frame) + "\n"};
    if (!cell) throw new Error("A cell is required to save selective dynamics.");
    // For reports without POSCAR headers, preserve contiguous runs and atom order.
    const symbols = [], sizes = [];
    for (const [symbol] of atoms) {
        if (symbols.at(-1) !== symbol) {
            symbols.push(symbol);
            sizes.push(0);
        }
        sizes[sizes.length - 1]++;
    }
    const lines = ["Q-Robot", "1.0", ...cell.map(row => row.join(" ")),
        (groups?.symbols || symbols).join(" "), (groups?.sizes || sizes).join(" ")];
    if (flags.length) lines.push("Selective dynamics");
    lines.push("Cartesian");
    atoms.forEach((atom, i) => lines.push([...atom.slice(1), ...(flags[i] || "")].join(" ")));
    return {name:"POSCAR.vasp", text:lines.join("\n") + "\n"};
}

function transformAtoms(atoms, selected, {move, axis, degrees, origin}) {
    if (!selected.size) throw new Error("Choose atoms first.");
    const center = [0,0,0];
    if (!move && !origin) {
        for (const i of selected) {
            for (let k = 0; k < 3; k++) center[k] += atoms[i][k+1] / selected.size;
        }
    }
    const angle = degrees * Math.PI / 180;
    const u = (axis + 1) % 3, v = (axis + 2) % 3;
    return atoms.map((atom, i) => {
        if (!selected.has(i)) return atom;
        const xyz = atom.slice(1);
        if (move) {
            for (let k = 0; k < 3; k++) xyz[k] += move[k];
        } else {
            const a = xyz[u] - center[u], b = xyz[v] - center[v];
            xyz[u] = center[u] + a * Math.cos(angle) - b * Math.sin(angle);
            xyz[v] = center[v] + a * Math.sin(angle) + b * Math.cos(angle);
        }
        if (!xyz.every(Number.isFinite)) throw new Error("Enter finite coordinates or angles.");
        return [atom[0], ...xyz];
    });
}

if (typeof module !== "undefined") module.exports = parseStructure;

// Accept the plain qr dft JSON report or the launcher stdout envelope.
function readReport(text) {
    let data = JSON.parse(text);
    if (data.action === "dft" && data.returncode === 0) data = JSON.parse(data.stdout);
    const valid = v => Array.isArray(v) && v.length === 3 && v.every(Number.isFinite);
    if (data.schema !== "qrobot.structure.v1" || !Array.isArray(data.atoms) ||
        data.atoms.length < 1 || data.atoms.length > 10000 ||
        data.atoms.some(a => !Array.isArray(a) || !/^[A-Z][a-z]?$/.test(a[0]) || !valid(a.slice(1))) ||
        (data.cell != null && (!Array.isArray(data.cell) || data.cell.length !== 3 || !data.cell.every(valid)))) {
        throw new Error("Invalid Q-Robot structure report.");
    }
    const comment = data.cell ? 'Lattice="' + data.cell.flat().join(" ") + '"' : "";
    const model = parseStructure([data.atoms.length, comment, ...data.atoms.map(a => a.join(" "))].join("\n"));
    if (data.flags) {
        if (!Array.isArray(data.flags) || data.flags.length !== model.atoms.length ||
            !data.flags.every(f => typeof f === "string" && /^[TF]{3}$/.test(f))) throw new Error("Invalid constraints.");
        model.flags = data.flags;
    }
    model.report = data;
    return model;
}
if (typeof module !== "undefined") module.exports.readReport = readReport;
if (typeof module !== "undefined") Object.assign(module.exports, {exportGeometry, transformAtoms});
