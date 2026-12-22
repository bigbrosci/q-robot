"use strict";

// The desktop Community order is tested against gtk4/window.py.
const sections = [
    ["welcome","Welcome","M3 11L12 3l9 8M5 10v11h5v-7h4v7h5V10"],
    ["struct","Structure","M12 2 3 7v10l9 5 9-5V7ZM3 7l9 5 9-5M12 12v10"],
    ["scripts","Scripts","M3 5h18v14H3ZM7 9l3 3-3 3m6 0h4"],
    ["shortcuts","Shortcuts","M2 5h20v14H2ZM6 9h.1M10 9h.1M14 9h.1M18 9h.1M6 12h.1M10 12h.1M14 12h.1M18 12h.1M8 15h8"],
    ["resources","Resources","M12 6Q8 3 2 5v14q6-2 10 1 4-3 10-1V5q-6-2-10 1v14"],
    ["support","Support","M4 16v-5a8 8 0 0 1 16 0v5h-4v-6h4M4 10h4v6H4m16 0q0 5-8 5"],
    ["activate","Activate","M11 13a5 5 0 1 1 2 2l-6 6H3v-4l6-6"],
    ["model","Modeling","M12 3 2 8l10 5 10-5ZM2 12l10 5 10-5M2 16l10 5 10-5"],
    ["input","Inputs Prep.","M5 2h9l5 5v15H5ZM14 2v6h5M9 12h6m-6 5h6"],
    ["run","Run","M6 3v18l14-9Z"],
    ["analysis","Analysis","M3 3v18h18M7 16v-4m5 4V6m5 10V9"],
    ["ai","AI assistant","M3 4h18v13H9l-6 4ZM8 9h8m-8 4h5"]
];
const professional = {
    model:["Build surfaces, supercells and adsorption models.",["Slab builder","Supercell","Adsorption sites"],["Surface","Pt (111)"],["Layers","4"],["Vacuum per side","8 Å"],"Build model"],
    input:["Prepare a calculation folder from a structure.",["Models","INCAR","KPOINTS","POTCAR"],["Structure","Active model"],["Calculation folder","Choose folder…"],"Prepare inputs"],
    run:["Choose an optimization method and working folder.",["VASP","UMA","MACE","EMT","UFF"],["Working folder","From Inputs Prep."],["Task","Geometry optimization"],"Run calculation"],
    analysis:["Inspect relaxation results, reaction paths and electronic properties.",["Surface relaxation","NEB","DOS","Bands"],["Source","Calculation folder"],["Energy","E (σ → 0)"],"Read results"],
    ai:["Discuss structures and calculations with an AI assistant.",["Conversation","Structure summary"],["Model","Choose model…"],["Message","Ask about the active structure…"],"Send"]
};
const lockPath = "M5 10h14v11H5ZM8 10V7a4 4 0 0 1 8 0v3m-4 4v3";
const welcome = el("welcome");
const names = new Map(sections.map(([key, name]) => [key, name]));
names.set("settings","Settings");
let current;
function node(tag, text, style) {
    const result = document.createElement(tag);
    if (text != null) result.textContent = text;
    if (style) result.className = style;
    return result;
}
function icon(d) {
    const svg = document.createElementNS("http://www.w3.org/2000/svg","svg");
    svg.setAttribute("viewBox","0 0 24 24");
    svg.setAttribute("aria-hidden","true");
    const path = document.createElementNS(svg.namespaceURI,"path");
    path.setAttribute("d",d);
    svg.append(path);
    return svg;
}
function button(text, action, style) {
    const b = node("button",text,style);
    b.onclick = action;
    return b;
}
function go(key) {
    if (location.hash === "#"+key) navigate();
    else location.hash = key;
}
function page(title, detail) {
    const panel = node("section",null,"content");
    panel.append(node("h1",title),node("p",detail));
    el("page").replaceChildren(panel);
    return panel;
}
function link(label, url) {
    if (!/^https?:\/\//i.test(url)) return node("span",label);
    const a = node("a",label);
    a.href = url;
    a.target = "_blank";
    a.rel = "noopener noreferrer";
    return a;
}
function reference(scripts) {
    const records = scripts ? library.actions : library.resources;
    const panel = page(scripts ? "Scripts" : "Resources", scripts ?
        "Browse terminal commands and their effects. Commands run in your local Q-Robot installation." :
        "Browse the offline library. External links open separately.");
    const controls = node("div",null,"filters");
    const query = node("input");
    query.type = "search";
    query.placeholder = scripts ? "Search commands…" : "Search lessons, tags and tools…";
    query.setAttribute("aria-label",query.placeholder);
    const filter = node("select");
    filter.setAttribute("aria-label","Category");
    filter.add(new Option("All categories",""));
    for (const key of new Set(records.map(row => row.group))) filter.add(new Option(key,key));
    const list = node("div",null,"catalog");
    const total = node("p");
    total.setAttribute("role","status");
    controls.append(query,filter);
    panel.append(controls,total,list);
    function refresh() {
        const search = query.value.trim().toLowerCase();
        const rows = records.filter(row => (!filter.value || row.group === filter.value) &&
            JSON.stringify(row).toLowerCase().includes(search));
        total.textContent = rows.length + (scripts ? " commands" : " entries");
        list.replaceChildren();
        for (const item of rows) {
            const detail = node("details");
            const summary = node("summary",item.name || item.title);
            summary.append(node("small",item.topic || item.group));
            detail.append(summary,node("p",item.description));
            if (scripts) {
                detail.append(node("pre",item.usage));
                for (const [key,label] of [["effects","Effects"],["required_inputs","Inputs"],["outputs","Outputs"],["dependencies","Dependencies"]]) {
                    if (item[key]?.length) detail.append(node("h3",label),node("p",item[key].join(" · ")));
                }
            } else {
                if (item.steps) {
                    const steps = node("ol");
                    for (const step of item.steps) steps.append(node("li",step));
                    detail.append(steps);
                }
                for (const [key,value] of Object.entries(item.facts || {}))
                    detail.append(node("h3", key),node("p",String(value)));
                for (const [label,url] of Object.entries(item.links || {})) detail.append(link(label,url));
            }
            list.append(detail);
        }
    }
    query.oninput = filter.onchange = refresh;
    refresh();
    if (!scripts) {
        const sites = node("details");
        sites.append(node("summary","Research links"));
        for (const site of library.websites) sites.append(link(site.name,site.url));
        panel.prepend(sites);
    }
}
function support() {
    const panel = page("Support","Scan a code or use the group number to contact the community.");
    const grid = node("div",null,"contacts");
    for (const [title, account, src] of [["QQ group VI","1140206432","QQgroup_VI.jpg"],
        ["QQ group I","217821116","QQgroup_I.jpg"],["WeChat","BigBroSci","WeChat.jpg"],
        ["WeChat public account","大师兄科研网","public-account.jpg"]]) {
        const card = node("div");
        const image = node("img");
        image.alt = title + " QR code";
        image.src = "support/"+src;
        const a = node("a");
        a.href = image.src;
        a.target = "_blank";
        a.rel = "noopener";
        a.append(image);
        card.append(node("h2",title),node("p",account),a);
        grid.append(card);
    }
    panel.append(grid);
}
function activation() {
    const panel = page("Activate Q-Robot Professional","Use the desktop app on the computer you want to activate. This offline web edition does not collect license codes.");
    const list = node("ol",null,"guide");
    for (const text of ["Purchase or renew a license through Support.","In the desktop app, open Activate and copy your registration ID.",
        "Send the ID privately to the issuer.","Wait for the activation code for that device.","Paste the code in the desktop app and select Activate."])
        list.append(node("li",text));
    panel.append(list,button("Support",()=>go("support"),"primary"));
}
function preview(key) {
    const [description,tabs,...rows] = professional[key];
    const panel = page(names.get(key),description);
    const form = node("fieldset");
    form.disabled = true;
    const strip = node("div",null,"strip");
    for (const tab of tabs) strip.append(node("button",tab));
    form.append(strip);
    const action = rows.pop();
    for (const [name,value] of rows) {
        const label = node("label",name);
        const input = node("input");
        input.value = value;
        label.append(input);
        form.append(label);
    }
    form.append(node("button",action,"primary"));
    const bottom = node("div",null,"upgrade");
    bottom.append(node("p","Professional preview · Available in the desktop app"),button("Activate",()=>go("activate"),"primary"));
    panel.append(form,bottom);
}
const keys = [
    ["O","Open file",()=>el("file").click()],["1","Welcome",()=>go("welcome")],
    ["2","Structure",()=>go("struct")],["F1","Shortcuts",()=>go("shortcuts")],
    ["R","Reset view",()=>el("fit").click()],["+","Zoom in",()=>el("plus").click()],
    ["-","Zoom out",()=>el("minus").click()],["P","Export PNG",()=>el("save").click()]
];
function shortcuts() {
    const panel = page("Shortcuts","Use these shortcuts outside text fields. View controls apply in Structure.");
    const editing = [
        ["Shift + drag","Add atoms in a rectangle"],
        ["Esc","Cancel drag or box selection"],
        ["⌘ / Ctrl + Z","Undo selection or edit"],
        ["⌘ / Ctrl + Shift + Z","Redo"]
    ];
    for (const [key,name] of [...keys, ...editing]) {
        const row = node("div",name,"keyRow");
        row.append(node("kbd",key));
        panel.append(row);
    }
    panel.append(node("p","Click atoms to select them. Drag selected atoms to move them, drag the background to orbit, and scroll to zoom."));
}
function settings() {
    const panel = page("Settings","These preferences apply to the current browser session.");
    const label = node("label","Structure display");
    const style = el("style").cloneNode(true);
    style.id = "preference";
    style.value = el("style").value;
    style.onchange = () => {
        el("style").value = style.value;
        if (viewer) display();
    };
    label.append(style);
    const hints = node("label","Show mouse controls in Structure");
    const check = node("input");
    check.type = "checkbox";
    check.checked = !el("hint").hidden;
    check.onchange = () => { el("hint").hidden = !check.checked; };
    hints.prepend(check);
    panel.append(label,hints);
}
function navigate() {
    const key = location.hash.slice(1);
    current = names.has(key) ? key : "welcome";
    const title = names.get(current);
    document.title = "Q-Robot · " + title;
    el("section").textContent = title;
    el("workspace").classList.remove("expanded");
    el("menu").setAttribute("aria-expanded","false");
    for (const b of el("rail").querySelectorAll("button"))
        b.setAttribute("aria-current", b.dataset.page === current ? "page" : "false");
    const isScene = current === "struct";
    el("structure").hidden = el("save").hidden = !isScene;
    el("page").hidden = isScene;
    el("page").scrollTop = 0;
    if (isScene) {
        ensureRenderer().then(ok => {
            if (ok && current === "struct") {
                viewer.resize();
                viewer.render();
            }
        });
        return;
    }
    if (viewer && el("spin").checked) {
        viewer.spin(false);
        el("spin").checked = false;
    }
    if (current === "welcome") {
        el("page").replaceChildren(welcome);
        el("welcomeExample").textContent = structure ? "Return to structure →" : "Explore CO on Pt(111) →";
    } else if (professional[current]) preview(current);
    else if (current === "scripts" || current === "resources") reference(current === "scripts");
    else ({support,activate:activation,shortcuts,settings})[current]();
}
for (const [key,name,path] of sections) {
    const b = node("button",name);
    b.dataset.page = key;
    b.prepend(icon(path));
    if (professional[key]) {
        b.append(icon(lockPath));
        b.title = name + " · Professional preview";
    }
    el("sections").append(b);
}
el("settings").prepend(icon("M4 6h4m4 0h8M4 12h10m4 0h2M4 18h2m4 0h10M8 4v4h4V4ZM14 10v4h4v-4ZM6 16v4h4v-4Z"));
const today = new Date();
const quote = library.quotes[Math.floor(Date.UTC(today.getFullYear(),today.getMonth(),today.getDate())/86400000) % library.quotes.length];
el("quote").append(quote.text,node("cite",quote.source));
document.addEventListener("click",event => {
    const target = event.target.closest("[data-page]");
    if (target) go(target.dataset.page);
});
el("menu").onclick = () => {
    const open = el("workspace").classList.toggle("expanded");
    el("menu").setAttribute("aria-expanded",String(open));
};
el("open").onclick = welcome.querySelector("[data-open]").onclick = () => el("file").click();
function openStructure(file) {
    if (!file) return;
    if (current !== "struct") {
        location.hash = "struct";
        navigate();
    }
    readFile(file);
}
el("file").onchange = event => {
    openStructure(event.target.files[0]);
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
    openStructure(event.dataTransfer.files[0]);
};
document.addEventListener("keydown", event => {
    if (event.key === "Escape") {
        el("workspace").classList.remove("expanded");
        el("menu").setAttribute("aria-expanded","false");
    }
    if (event.ctrlKey || event.metaKey || event.altKey || event.target.matches("input,select,textarea")) return;
    const index = keys.findIndex(([key]) => key === event.key.toUpperCase());
    if (index < 0 || (index >= 4 && (current !== "struct" || !viewer))) return;
    event.preventDefault();
    keys[index][2]();
});
window.addEventListener("hashchange",navigate);
navigate();
