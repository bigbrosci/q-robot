"use strict";

const el = id => document.getElementById(id);
const colors = {C:"#72caca", O:"#fc605c", H:"#ffffff", N:"#498aff", Si:"#eabb88", S:"#ffcd48",
    Fe:"#ff8653", Cl:"#6adc78", P:"#ffa536", Cu:"#ee976f", Ti:"#bca3ff"};
const color = symbol => colors[symbol] || "#9ab7d9";
const paint = atom => color(atom.elem);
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
    viewer.addLabel(tag, {position:atom, fontSize:13, backgroundColor:"#005c66", inFront:true});
    el("atom").textContent = tag + "\n" + [atom.x, atom.y, atom.z].map(x => x.toFixed(4)).join("   ") + " Å";
    viewer.render();
}

function load(text, name, example = false) {
    const next = parseStructure(text, name);
    viewer.spin(false);
    el("spin").checked = false;
    viewer.clear();
    structure = next;
    model = viewer.addModel(next.xyz, "xyz");
    viewer.setClickable({}, true, inspectAtom);
    el("cellRow").hidden = !next.cell;
    el("cell").checked = true;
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
    viewer.rotate(24, "x");
    viewer.rotate(-32, "y");
    viewer.zoomTo();
    viewer.zoom(next.cell ? 0.84 : 1.14);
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
        const text = await file.text();
        if (id === request) load(text, file.name);
    } catch (error) {
        if (id === request) showError(error.message);
    }
}

function start() {
    const engine = window.$3Dmol || window["3Dmol"];
    viewer = engine.createViewer(el("scene"), {backgroundColor:"#102234", antialias:true});
    viewer.setProjection("orthographic");
    for (const name of Object.keys(samples)) el("example").add(new Option(name, name));
    el("example").onchange = event => {
        request++;
        load(samples[event.target.value], event.target.value, true);
    };
    el("open").onclick = () => el("file").click();
    el("file").onchange = event => {
        readFile(event.target.files[0]);
        event.target.value = "";
    };
    document.ondragover = event => {
        event.preventDefault();
        document.body.classList.add("drag");
    };
    document.ondragleave = () => document.body.classList.remove("drag");
    document.ondrop = event => {
        event.preventDefault();
        document.body.classList.remove("drag");
        readFile(event.dataTransfer.files[0]);
    };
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
    new ResizeObserver(() => viewer.resize()).observe(el("scene"));
    load(samples.Fullerene, "Fullerene", true);
}

try {
    start();
} catch (error) {
    console.error(error);
    showError("Unable to start the 3D viewer. Open the complete web folder in a browser with WebGL enabled. " + error.message);
}
