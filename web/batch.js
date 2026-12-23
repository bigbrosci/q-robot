"use strict";

// Reports are local data. Never interpret their paths as URLs or markup.
function batchReport(text) {
    if (!text.trimStart().startsWith("{")) return null;
    const payload = JSON.parse(text);
    const data = payload.action === "summary" ? payload.data : payload;
    if (data?.schema !== "qrobot.summary.v1") return null;
    if (!Array.isArray(data.runs) || !data.runs.every(row =>
        typeof row?.directory === "string" && typeof row.status === "string" &&
        Array.isArray(row.diagnostics) && Array.isArray(row.warnings))) {
        throw new Error("Invalid Q-Robot calculation summary.");
    }
    return data.runs;
}

function showBatch(runs) {
    const dialog = el("batch");
    const filter = el("batchFilter");
    filter.value = "";
    const rows = runs.map(row => ({...row,
        notes:[...row.diagnostics.map(d => d.code + " · " + d.hint), ...row.warnings].join("\n"),
        bands:row.eigenval?.bands, ef:row.doscar?.fermi_eV}));
    const columns = [["directory","Folder"], ["status","Status"], ["sigma0_eV","E(σ→0) eV"],
        ["toten_eV","TOTEN eV"], ["max_force_eV_A","Max |F| eV/Å"], ["ionic_step","Ionic"],
        ["electronic_step","SCF"], ["bands","Bands"], ["ef","DOS EF eV"], ["notes","Diagnostics"]];
    let order = "", direction = 1;
    const header = node("tr");
    el("batchHead").replaceChildren(header);
    for (const [key,title] of columns) {
        const th = node("th");
        const button = node("button",title);
        button.onclick = () => {
            direction = order === key ? -direction : 1;
            order = key;
            for (const cell of header.children) cell.removeAttribute("aria-sort");
            th.setAttribute("aria-sort",direction === 1 ? "ascending" : "descending");
            rows.sort((a,b) => {
                const x = a[key], y = b[key];
                if (x == null || y == null) return Number(x == null) - Number(y == null);
                return direction * (typeof x === "number" ? x-y : String(x).localeCompare(String(y)));
            });
            draw();
        };
        th.append(button);
        header.append(th);
    }
    function draw() {
        const body = el("batchRows");
        body.replaceChildren();
        for (const row of rows) {
            if (![row.directory,row.status,row.notes].join(" ").toLowerCase().includes(filter.value.toLowerCase())) continue;
            const tr = node("tr");
            for (const [key] of columns) {
                const value = row[key];
                const cell = node("td", typeof value === "number" && !Number.isInteger(value)
                    ? value.toFixed(6) : value ?? "—");
                if (key === "directory" && typeof row.structure?.text === "string") {
                    const open = node("button",value);
                    open.title = "Open " + row.structure.name;
                    open.onclick = tr.ondblclick = async () => {
                        try {
                            if (!await ensureRenderer()) throw new Error("WebGL unavailable");
                            load(row.structure.text, row.directory + "/" + row.structure.name);
                            dialog.close();
                        } catch (error) { el("batchNote").textContent = error.message; }
                    };
                    cell.replaceChildren(open);
                }
                tr.append(cell);
            }
            body.append(tr);
        }
        el("batchNote").textContent = body.children.length + " of " + rows.length +
            " calculations · Local files only · Scheduler unchecked";
    }
    filter.oninput = draw;
    draw();
    dialog.showModal();
}

document.getElementById("batchOpen").onclick = () => el("batch").showModal();
document.getElementById("batchClose").onclick = () => el("batch").close();
document.getElementById("batchFile").onclick = () => {
    el("batch").close();
    el("file").click();
};
