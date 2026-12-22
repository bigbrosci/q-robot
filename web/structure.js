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
    const counts = new Map();
    let cell = null;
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
        let row = /^s/i.test(fields(7)[0]) ? 8 : 7;
        const mode = fields(row++)[0];
        check(/^[dck]/i.test(mode), "Expected Direct or Cartesian coordinates.");
        symbols.forEach((symbol, i) => {
            for (let j = 0; j < sizes[i]; j++) {
                const v = vector(fields(row++));
                add(symbol, /^d/i.test(mode)
                    ? [0, 1, 2].map(axis => v.reduce((sum, x, m) => sum + x * cell[m][axis], 0))
                    : scale(v));
            }
        });
    }
    const comment = cell ? 'Lattice="' + cell.flat().join(" ") + '"' : "Q-Robot";
    return {atoms, cell, counts, xyz: [atoms.length, comment, ...atoms.map(a => a.join(" "))].join("\n")};
}

if (typeof module !== "undefined") module.exports = parseStructure;
