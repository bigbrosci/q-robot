"use strict";

const el = id => document.getElementById(id);
const colors = {C:"#72caca", O:"#fc605c", H:"#ffffff", N:"#498aff", Si:"#eabb88", S:"#ffcd48",
    Pt:"#c7d1e3", Pd:"#afc5de", Ru:"#abbfcd", Au:"#ffc84c", Fe:"#ff8653", Cl:"#6adc78", P:"#ffa536", Cu:"#ee976f", Ti:"#bca3ff"};
const color = symbol => colors[symbol] || "#9ab7d9";
const selectedAtoms = new Set();
const edits = [], redos = [];
let originalAtoms, originalFlags, drag;

function snapshot() {
    return {atoms:structure.atoms, flags:structure.flags, selection:[...selectedAtoms], pair:picked.slice()};
}

function remember() {
    edits.push(snapshot());
    if (edits.length > 30) edits.shift();
    redos.length = 0;
}

function restore(from, to) {
    if (!from.length || drag) return;
    to.push(snapshot());
    const state = from.pop();
    selectedAtoms.clear();
    state.selection.forEach(i => selectedAtoms.add(i));
    picked = state.pair;
    structure.flags = state.flags;
    rebuild(state.atoms);
}

const paint = atom => selectedAtoms.has(atom.index) ? "#ff4fc3" : el("fixed").checked && structure.flags[atom.index] === "FFF"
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

let arrowShapes = [];
function drawForces() {
    for (const shape of arrowShapes) viewer.removeShape(shape);
    arrowShapes = [];
    if (!el("arrowsRow").hidden && el("arrows").checked) {
        const forces = structure.report.quantities.force.forces;
        const max = Math.max(...forces.map(f => Math.hypot(...f)));
        forces.forEach(([a,b,c],i) => {
            if (!max || !Math.hypot(a,b,c)) return;
            const [,x,y,z] = structure.atoms[i];
            arrowShapes.push(viewer.addArrow({start:{x,y,z},
                end:{x:x+2*a/max,y:y+2*b/max,z:z+2*c/max},radius:0.055,color:"#ffb329"}));
        });
    }
    viewer.render();
}

function showQuantities(report) {
    const lines = [];
    if (report?.constraint_warning) lines.push(report.constraint_warning);
    for (const [key, raw] of Object.entries(report?.quantities?.energy || {})) {
        const last = Array.isArray(raw) ? raw.at(-1) : raw;
        if (Number.isFinite(last)) lines.push(key + "  " + last.toFixed(6) + (/TOTEN|energy|enthalpy/i.test(key) ? " eV" : ""));
    }
    el("arrowsRow").hidden = true;
    const forces = report?.quantities?.force?.forces;
    if (Array.isArray(forces) && forces.length === structure.atoms.length &&
        forces.every(f => Array.isArray(f) && f.length === 3 && f.every(Number.isFinite))) {
        el("arrowsRow").hidden = false;
        lines.push("Max |F|, all atoms  " + Math.max(...forces.map(f => Math.hypot(...f))).toFixed(4) + " eV/Å");
    }
    const others = Object.keys(report?.quantities || {}).filter(k => k !== "energy" && k !== "force");
    if (others.length) lines.push("Also in JSON  " + others.join(", "));
    el("results").hidden = !lines.length;
    el("quantities").textContent = lines.join("\n");
    drawForces();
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

function updateSelection() {
    el("constraints").hidden = !structure.cell;
    el("freeze").disabled = el("release").disabled = !selectedAtoms.size;
    const frozen = structure.flags.filter(f => f === "FFF").length;
    el("fixedRow").hidden = !frozen;
    el("fixedLabel").textContent = "Dim " + frozen + " fixed atoms";
    el("selection").textContent = selectedAtoms.size + " selected";
    el("apply").disabled = el("deselect").disabled = !selectedAtoms.size;
    el("undo").disabled = !edits.length;
    el("redo").disabled = !redos.length;
    const last = Array.from(selectedAtoms).at(-1);
    el("atom").textContent = last === undefined ? "Click atoms to select or deselect." :
        tagOf(last) + " · " + structure.atoms[last].slice(1).map(x => x.toFixed(4)).join("  ") +
        " Å" + (structure.flags[last] ? " · " + structure.flags[last] : "");
    display();
}

function inspectAtom(atom) {
    remember();
    if (!selectedAtoms.delete(atom.index)) selectedAtoms.add(atom.index);
    viewer.removeAllLabels();
    if (el("slab").checked) {
        measurePair(picked.length === 1 && picked[0] !== atom.index ? [picked[0], atom.index] : [atom.index]);
    } else if (selectedAtoms.has(atom.index)) {
        viewer.addLabel(tagOf(atom.index), {position:atom, fontSize:13, backgroundColor:"#005c66", inFront:true});
    }
    updateSelection();
}

function rebuild(atoms) {
    const view = viewer.getView();
    arrowShapes = [];
    viewer.clear();
    structure.atoms = atoms;
    structure.xyz = xyzFrame(structure);
    model = viewer.addModel(structure.xyz, "xyz");
    viewer.setClickable({}, true, inspectAtom);
    viewer.setView(view);
    unitCell();
    measurePair(picked);
    showQuantities(atoms === originalAtoms ? structure.report : null);
    el("source").textContent = atoms !== originalAtoms || structure.flags !== originalFlags ? "EDITED" : structure.source;
    el("error").hidden = true;
    updateSelection();
}

function setConstraints(flags) {
    if (!structure.cell || !selectedAtoms.size) return;
    const next = structure.atoms.map((_,i) => selectedAtoms.has(i) ? flags : structure.flags[i] || "TTT");
    if (next.every((f,i) => f === (structure.flags[i] || "TTT"))) return;
    remember();
    structure.flags = next;
    if (flags === "FFF") el("fixed").checked = true;
    rebuild(structure.atoms);
}

function setupEditor() {
    el("arrows").onchange = drawForces;
    el("freeze").onclick = () => setConstraints("FFF");
    el("release").onclick = () => setConstraints("TTT");
    el("selectAll").onclick = () => {
        if (selectedAtoms.size === structure.atoms.length) return;
        remember();
        structure.atoms.forEach((_,i) => selectedAtoms.add(i));
        updateSelection();
    };
    el("deselect").onclick = () => {
        remember();
        selectedAtoms.clear();
        measurePair();
        updateSelection();
    };
    el("operation").onchange = () => {
        const rotate = el("operation").value === "rotate";
        el("translation").hidden = rotate;
        el("rotation").hidden = !rotate;
        for (const id of ["dx","dy","dz"]) el(id).disabled = rotate;
        el("degrees").disabled = !rotate;
    };
    el("operation").onchange();
    el("editAtoms").onsubmit = event => {
        event.preventDefault();
        try {
            const atoms = transformAtoms(structure.atoms, selectedAtoms, {
                move: el("operation").value === "move" ? ["dx","dy","dz"].map(id => el(id).valueAsNumber) : null,
                axis: el("axis").selectedIndex, degrees: el("degrees").valueAsNumber,
                origin: el("pivot").selectedIndex === 1
            });
            if (!atoms.some((row,i) => row.some((x,k) => x !== structure.atoms[i][k]))) {
                showError("No change. Try a nonzero offset or a different rotation center.");
                return;
            }
            remember();
            rebuild(atoms);
        } catch (error) { showError(error.message); }
    };
    el("undo").onclick = () => restore(edits, redos);
    el("redo").onclick = () => restore(redos, edits);
    setupDragging();
    el("download").onclick = () => {
        try {
            const {name,text} = exportGeometry(structure);
            const link = document.createElement("a");
            link.href = URL.createObjectURL(new Blob([text], {type:"text/plain"}));
            link.download = name;
            link.click();
            setTimeout(() => URL.revokeObjectURL(link.href), 30000);
        } catch (error) { showError(error.message); }
    };
}

function load(text, name, example = false) {
    const next = text.trimStart().startsWith("{") ? readReport(text) : parseStructure(text, name);
    cancelDrag();
    viewer.spin(false);
    el("spin").checked = false;
    arrowShapes = [];
    viewer.clear();
    selectedAtoms.clear();
    edits.length = redos.length = 0;
    originalAtoms = next.atoms;
    originalFlags = next.flags;
    el("arrows").checked = false;
    setBoxMode(false);
    structure = next;
    model = viewer.addModel(next.xyz, "xyz");
    viewer.setClickable({}, true, inspectAtom);
    el("cellRow").hidden = !next.cell;
    el("cell").checked = true;
    const demo = example && name === "CO on Pt(111)";
    if (demo) el("cell").checked = false;
    el("fixed").checked = next.flags.includes("FFF");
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
    el("source").textContent = next.source = example ? "EXAMPLE" : "LOCAL FILE";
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
    viewer.setView([0,0,0,0,0,0,0,1]);
    updateSelection();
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
    el("download").disabled = el("save").disabled = false;
}

let request = 0;
async function readFile(file) {
    if (!file) return;
    const id = ++request;
    try {
        if (file.size > 8 * 1024 * 1024) throw new Error("Open a file smaller than 8 MB.");
        const text = await file.text();
        if (id !== request) return;
        const runs = batchReport(text);
        if (runs) return showBatch(runs);
        if (!await ensureRenderer()) return;
        if (id === request) load(text, file.name);
    } catch (error) {
        if (id === request) showError(error.message);
    }
}

function startRenderer() {
    const engine = window.$3Dmol || window["3Dmol"];
    viewer = engine.createViewer(el("scene"), {backgroundColor:"#102234", antialias:true});
    viewer.setProjection("orthographic");
    setupEditor();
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

// Orthographic projection has two perpendicular screen axes. Invert those
// rows to keep a dragged group at its original depth, even after orbit/zoom.
function screenAxes() {
    const [o,...basis] = viewer.modelToScreen([{}, {x:1}, {y:1}, {z:1}]);
    return ["x","y"].map(key => {
        const row = basis.map(p => p[key] - o[key]);
        const scale = row.reduce((n,x) => n + x*x, 0);
        return row.map(x => x / scale);
    });
}

function setBoxMode(active) {
    el("boxSelect").setAttribute("aria-pressed", String(active));
    el("scene").classList.toggle("boxMode", active);
    el("hint").textContent = active ? "Draw a box to select · Shift adds atoms · Esc cancels" :
        "Shift-drag to select · Drag selected atoms to move · Drag background to orbit";
}

function endDrag() {
    const previous = drag;
    if (drag?.frame) cancelAnimationFrame(drag.frame);
    drag = null;
    el("marquee").hidden = true;
    el("scene").classList.remove("moving");
    setBoxMode(false);
    return previous;
}

function cancelDrag() {
    if (endDrag()?.move) rebuild(structure.atoms);
}

function startDrag(event) {
    if (event.button !== 0 || drag || !structure) return;
    el("scene").focus({preventScroll:true});
    const box = event.shiftKey || el("scene").classList.contains("boxMode");
    if (!box && !selectedAtoms.size) return;
    const {x,y} = viewer.mouseXY(event.pageX, event.pageY);
    const atoms = model.selectedAtoms({});
    const hit = viewer.targetedObjects(x, y, atoms)[0]?.clickable;
    if (!box && !selectedAtoms.has(hit?.index)) return; // Let 3Dmol orbit or pick.
    event.preventDefault();
    event.stopPropagation();
    viewer.spin(false);
    el("spin").checked = false;
    drag = {box, hit, atoms, add:event.shiftKey, x:event.pageX, y:event.pageY};
}

function previewDrag(event) {
    if (!drag) return;
    event.preventDefault();
    event.stopPropagation();
    const dx = event.pageX - drag.x, dy = event.pageY - drag.y;
    if (!drag.active && Math.hypot(dx,dy) < 4) return;
    drag.active = true;
    if (drag.box) {
        const bounds = el("stage").getBoundingClientRect();
        const rect = el("marquee");
        rect.hidden = false;
        Object.assign(rect.style, {
            left: Math.min(event.pageX,drag.x) - scrollX - bounds.left + "px",
            top: Math.min(event.pageY,drag.y) - scrollY - bounds.top + "px",
            width: Math.abs(dx) + "px", height: Math.abs(dy) + "px"
        });
        return;
    }
    if (!drag.axes) {
        drag.axes = screenAxes();
        for (const shape of arrowShapes) viewer.removeShape(shape);
        arrowShapes = [];
        viewer.removeAllLabels();
        el("scene").classList.add("moving");
    }
    const [right,down] = drag.axes;
    drag.move = right.map((x,i) => x*dx + down[i]*dy);
    // Preview in the renderer only. Commit once on release and refresh bonds.
    for (const i of selectedAtoms) {
        const [,x,y,z] = structure.atoms[i];
        Object.assign(drag.atoms[i], {x:x+drag.move[0], y:y+drag.move[1], z:z+drag.move[2]});
    }
    if (!drag.frame) drag.frame = requestAnimationFrame(() => {
        drag.frame = null;
        display();
    });
}

function finishDrag(event) {
    if (!drag || event.button !== 0) return;
    previewDrag(event);
    const d = endDrag();
    if (!d.active) {
        if (d.hit) inspectAtom(d.hit);
        return;
    }
    if (d.box) {
        const selection = new Set(d.add ? selectedAtoms : []);
        viewer.modelToScreen(d.atoms).forEach(({x,y},i) => {
            if ((x-d.x)*(x-event.pageX) <= 0 && (y-d.y)*(y-event.pageY) <= 0) selection.add(i);
        });
        if (selection.size === selectedAtoms.size && [...selection].every(i => selectedAtoms.has(i))) return;
        remember();
        selectedAtoms.clear();
        selection.forEach(i => selectedAtoms.add(i));
        measurePair();
        updateSelection();
    } else {
        if (d.move.every(x => x === 0)) return rebuild(structure.atoms);
        const atoms = transformAtoms(structure.atoms, selectedAtoms, {move:d.move});
        remember();
        rebuild(atoms);
    }
}

function setupDragging() {
    el("boxSelect").onclick = () => setBoxMode(!el("scene").classList.contains("boxMode"));
    el("scene").addEventListener("mousedown", startDrag, true);
    window.addEventListener("mousemove", previewDrag, true);
    window.addEventListener("mouseup", finishDrag, true);
    window.addEventListener("blur", cancelDrag);
    window.addEventListener("resize", cancelDrag);
    window.addEventListener("hashchange", cancelDrag);
    window.addEventListener("wheel", event => {
        if (drag) {
            event.preventDefault();
            event.stopPropagation();
        }
    }, {capture:true, passive:false});
    document.addEventListener("keydown", event => {
        if (el("structure").hidden || event.target.matches("input,select,textarea,[contenteditable]")) return;
        if (event.key === "Escape") cancelDrag();
        if (!(event.ctrlKey || event.metaKey) || event.altKey) return;
        const key = event.key.toLowerCase();
        if (key !== "z" && key !== "y") return;
        event.preventDefault();
        if (drag) return cancelDrag();
        el(key === "y" || event.shiftKey ? "redo" : "undo").click();
    });
}
