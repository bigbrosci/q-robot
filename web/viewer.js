"use strict";

const el = id => document.getElementById(id);
const colors = {C:"#72caca", O:"#fc605c", H:"#ffffff", N:"#498aff", Si:"#eabb88", S:"#ffcd48",
    Pt:"#c7d1e3", Pd:"#afc5de", Ru:"#abbfcd", Au:"#ffc84c", Fe:"#ff8653", Cl:"#6adc78", P:"#ffa536", Cu:"#ee976f", Ti:"#bca3ff"};
const color = symbol => colors[symbol] || "#9ab7d9";
const paint = atom => el("fixed").checked && structure.flags[atom.index] === "FFF"
    ? "#507090" : color(atom.elem);
let picked = [];
const tagOf = index => structure.atoms[index][0] + " " + (index+1);

function measurePair(indices = []) {
    picked = indices;
    viewer.removeAllLabels();
    if (!el("slab").checked) return;
    try {
        const stats = slabGeometry.measure(structure, indices.length === 2 ? indices : null);
        el("stats").textContent = "Area  " + stats.area_A2.toFixed(2) + " Å²\nLargest normal gap  " +
            stats.largest_gap_A.toFixed(2) + " Å\nNuclear span  " + stats.nuclear_span_A.toFixed(2) + " Å";
        let message = "Pick a reference atom, then an adsorbate atom.";
        if (indices.length === 1) message = tagOf(indices[0]) + " · Select the second atom.";
        if (stats.pair) {
            const v = stats.pair;
            message = indices.map(tagOf).join(" → ") + "   ·   " + v.distance_A.toFixed(3) + " Å\n" +
                "Height Δ  " + v.signed_height_A.toFixed(3) + " Å\nLateral  " + v.lateral_A.toFixed(3) + " Å";
            if (v.image_shift_ab.some(Boolean)) message += "\nImage shift (a, b)  " + v.image_shift_ab.join(", ");
        }
        el("pair").textContent = message;
        for (const i of indices) {
            const [,x,y,z] = structure.atoms[i];
            viewer.addLabel(tagOf(i), {position:{x,y,z}, fontSize:13, backgroundColor:"#005c66", inFront:true});
        }
    } catch (error) {
        el("stats").textContent = "";
        el("pair").textContent = error.message;
    }
}

function slabView(side) {
    try {
        const {normal} = slabGeometry.measure(structure);
        viewer.spin(false);
        el("spin").checked = false;
        const view = home.slice();
        view.splice(4, 4, ...slabGeometry.orientation(normal, side));
        viewer.setView(view);
        viewer.render();
    } catch (error) { showError(error.message); }
}

function showQuantities(report) {
    const lines = [];
    if (report?.constraint_warning) lines.push(report.constraint_warning);
    for (const [key, raw] of Object.entries(report?.quantities?.energy || {})) {
        const last = Array.isArray(raw) ? raw.at(-1) : raw;
        if (Number.isFinite(last)) lines.push(key + "  " + last.toFixed(6) + (/TOTEN|energy|enthalpy/i.test(key) ? " eV" : ""));
    }
    const forces = report?.quantities?.force?.forces;
    if (Array.isArray(forces) && forces.length === structure.atoms.length &&
        forces.every(f => Array.isArray(f) && f.length === 3 && f.every(Number.isFinite))) {
        lines.push("Max |F|, all atoms  " + Math.max(...forces.map(f => Math.hypot(...f))).toFixed(4) + " eV/Å");
    }
    const others = Object.keys(report?.quantities || {}).filter(k => k !== "energy" && k !== "force");
    if (others.length) lines.push("Also in JSON  " + others.join(", "));
    el("results").hidden = !lines.length;
    el("quantities").textContent = lines.join("\n");
}
let viewer, model, structure, home;

function showError(message) {
    el("error").textContent = message;
    el("error").hidden = false;
}

function display() {
    const styles = {
        ball: {sphere:{scale:0.27, colorfunc:paint}, stick:{radius:0.12, color:"#7198ae"}},
        space: {sphere:{scale:1, colorfunc:paint}},
        stick: {stick:{radius:0.18, colorfunc:paint}, sphere:{radius:0.19, colorfunc:paint}}
    };
    viewer.setStyle({}, styles[el("style").value]);
    if (el("style").value === "ball" && el("slab").checked) {
        viewer.setStyle({elem:["Pt","Pd","Ru","Au","Cu","Ni","Rh","Fe","Co","Ag"]},
            {sphere:{scale:0.64, colorfunc:paint},stick:{radius:0.10,color:"#7198ae"}});
    }
    viewer.render();
}

function unitCell() {
    if (!structure.cell) return;
    if (el("cell").checked) viewer.addUnitCell(model, {box:{color:"#80c8eb", radius:0.023}});
    else viewer.removeUnitCell(model);
    viewer.render();
}

function inspectAtom(atom) {
    viewer.removeAllLabels();
    const tag = atom.elem + " · " + (atom.index + 1);
    if (el("slab").checked) {
        measurePair(picked.length === 1 && picked[0] !== atom.index ? [picked[0], atom.index] : [atom.index]);
    } else viewer.addLabel(tag, {position:atom, fontSize:13, backgroundColor:"#005c66", inFront:true});
    el("atom").textContent = tag + "\n" + [atom.x, atom.y, atom.z].map(x => x.toFixed(4)).join("   ") + " Å";
    if (structure.flags.length) el("atom").textContent += "\nSelective dynamics  " + structure.flags[atom.index];
    viewer.render();
}

function load(text, name, example = false) {
    const next = text.trimStart().startsWith("{") ? readReport(text) : parseStructure(text, name);
    viewer.spin(false);
    el("spin").checked = false;
    viewer.clear();
    structure = next;
    model = viewer.addModel(next.xyz, "xyz");
    viewer.setClickable({}, true, inspectAtom);
    el("cellRow").hidden = !next.cell;
    el("cell").checked = true;
    const demo = example && name === "CO on Pt(111)";
    if (demo) el("cell").checked = false;
    const frozen = next.flags.filter(f => f === "FFF").length;
    el("fixedRow").hidden = !frozen;
    el("fixedLabel").textContent = "Dim " + frozen + " fixed atoms";
    el("fixed").checked = Boolean(frozen);
    el("slabSection").hidden = !next.cell;
    el("slab").checked = Boolean(next.cell && (demo || next.report?.surface));
    el("slabDetails").hidden = !el("slab").checked;
    showQuantities(next.report);
    const ids = next.report?.surface?.pair?.indices_zero_based;
    const validPair = Array.isArray(ids) && ids.length === 2 &&
        ids.every(i => Number.isInteger(i) && i >= 0 && i < next.atoms.length);
    measurePair(demo ? [58,64] : validPair ? ids : []);
    el("lattice").textContent = next.cell
        ? "a, b, c  ·  " + next.cell.map(v => Math.hypot(...v).toFixed(3)).join(", ") + " Å" : "";
    el("name").textContent = name;
    el("source").textContent = example ? "EXAMPLE" : "LOCAL FILE";
    el("example").value = example ? name : "";
    el("count").textContent = next.atoms.length + (next.atoms.length === 1 ? " atom" : " atoms");
    el("formula").textContent = [...next.counts].map(([symbol, n]) =>
        symbol + (n === 1 ? "" : String(n).replace(/\d/g, d => "₀₁₂₃₄₅₆₇₈₉"[d]))).join("");
    el("elements").replaceChildren();
    for (const [symbol, n] of next.counts) {
        const item = document.createElement("span");
        const dot = document.createElement("i");
        dot.style.background = color(symbol);
        item.append(dot, symbol + "  " + n);
        el("elements").append(item);
    }
    el("atom").textContent = "Select an atom to see its Cartesian coordinates.";
    viewer.setView([0,0,0,0,0,0,0,1]);
    display();
    unitCell();
    if (demo) {
        viewer.rotate(-20, "z");
        viewer.rotate(-66, "x");
    } else {
        viewer.rotate(24, "x");
        viewer.rotate(-32, "y");
    }
    viewer.zoomTo();
    viewer.zoom(demo ? 1.22 : next.cell ? 0.84 : 1.14);
    viewer.render();
    home = viewer.getView();
    el("error").hidden = true;
    el("save").disabled = false;
}

let request = 0;
async function readFile(file) {
    if (!file) return;
    const id = ++request;
    try {
        if (file.size > 8 * 1024 * 1024) throw new Error("Open a file smaller than 8 MB.");
        if (!await ensureRenderer()) return;
        const text = await file.text();
        if (id === request) load(text, file.name);
    } catch (error) {
        if (id === request) showError(error.message);
    }
}

function startRenderer() {
    const engine = window.$3Dmol || window["3Dmol"];
    viewer = engine.createViewer(el("scene"), {backgroundColor:"#102234", antialias:true});
    viewer.setProjection("orthographic");
    for (const name of Object.keys(samples)) el("example").add(new Option(name, name));
    el("example").onchange = event => {
        request++;
        load(samples[event.target.value], event.target.value, true);
    };
    el("slab").onchange = () => {
        el("slabDetails").hidden = !el("slab").checked;
        measurePair();
        display();
    };
    el("clear").onclick = () => {
        measurePair();
        el("atom").textContent = "Select an atom to see its Cartesian coordinates.";
        viewer.render();
    };
    el("topView").onclick = () => slabView(false);
    el("sideView").onclick = () => slabView(true);
    el("fixed").onchange = display;
    el("style").onchange = display;
    el("cell").onchange = unitCell;
    el("spin").onchange = () => viewer.spin(el("spin").checked ? "y" : false, 0.5);
    el("fit").onclick = () => {
        viewer.spin(false);
        el("spin").checked = false;
        viewer.setView(home);
        viewer.render();
    };
    el("plus").onclick = () => viewer.zoom(1.2);
    el("minus").onclick = () => viewer.zoom(1 / 1.2);
    el("save").onclick = () => {
        viewer.render();
        const link = document.createElement("a");
        link.href = viewer.pngURI();
        link.download = "Q-Robot.png";
        link.click();
    };
    new ResizeObserver(() => {
        if (el("scene").clientWidth) viewer.resize();
    }).observe(el("scene"));
    load(samples["CO on Pt(111)"], "CO on Pt(111)", true);
}

// A missing local library or unavailable WebGL must never block navigation.
let rendererReady;
function ensureRenderer() {
    if (rendererReady) return rendererReady;
    rendererReady = new Promise((resolve, reject) => {
        const script = document.createElement("script");
        const timeout = setTimeout(() => reject(new Error("Renderer timed out. Reopen the complete web folder.")), 8000);
        script.src = "vendor/3Dmol-min.js";
        script.onload = () => { clearTimeout(timeout); resolve(); };
        script.onerror = () => { clearTimeout(timeout); reject(new Error("Missing local 3Dmol.js library.")); };
        document.head.append(script);
    }).then(() => {
        startRenderer();
        el("scene").querySelector("canvas")?.addEventListener("webglcontextlost", () =>
            showError("3D graphics stopped. Reload this page to restore the viewer."));
        return true;
    }).catch(error => {
        showError("The 3D viewer requires WebGL and the full web folder. " + error.message);
        return false;
    });
    return rendererReady;
}
