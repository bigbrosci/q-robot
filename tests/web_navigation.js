// Browser smoke test. Append to a temporary copy of web/navigation.js.
(async function checkNavigation() {
    const check = (condition, message) => { if (!condition) throw new Error(message); };
    const visit = key => {
        history.replaceState(null, "", "#" + key);
        navigate();
        check(current === key, key);
        for (const target of document.querySelectorAll("button,canvas,h1")) {
            if (!target.offsetWidth) continue;
            for (const type of ["mouseover","mousemove","pointermove"])
                target.dispatchEvent(new MouseEvent(type, {bubbles:true,clientX:100,clientY:110}));
        }
        check(!/connecting\.\.\.|connecting…/i.test(document.body.innerText), "Cursor popup");
    };
    try {
        check(current === "welcome" && !viewer, "Welcome should work without WebGL");
        visit("struct");
        check(await ensureRenderer(), "Renderer");
        check(structure.atoms.length === 66, "Catalyst");
        const original = structure;
        for (const key of names.keys()) {
            visit(key);
            if (professional[key]) check(document.querySelector("fieldset:disabled") &&
                document.querySelector(".upgrade button").textContent === "Activate", key);
            if (key === "scripts" || key === "resources") {
                const search = document.querySelector("input[type=search]");
                search.value = key === "scripts" ? "check_converge" : "INCAR";
                search.dispatchEvent(new Event("input"));
                check(document.querySelector(".catalog details"), "Search " + key);
            }
        }
        visit("struct");
        check(structure === original, "Return to model");
        const clickAtom = i => {
            const {x,y} = viewer.modelToScreen(model.selectedAtoms({})[i]);
            const target = document.elementFromPoint(x,y);
            for (const type of ["mousedown","mouseup","click"])
                target.dispatchEvent(new MouseEvent(type, {bubbles:true,clientX:x,clientY:y,view:window}));
        };
        clickAtom(65);
        check(selectedAtoms.size === 1, "Pick in the default slab");
        el("dz").value = "0.1";
        el("apply").click();
        check(exportGeometry(structure).name === "POSCAR.vasp" && !el("undo").disabled, "Edit slab");
        load("3\nexample\nC -1 0 0\nO 1 0 0\nH 0 3 0", "test.xyz");
        clickAtom(0);
        clickAtom(1);
        check(selectedAtoms.size === 2, "Atom picking " + Array.from(selectedAtoms));
        el("dz").value = "1";
        el("apply").click();
        check(structure.atoms[0][3] === 1 && structure.atoms[2][3] === 0, "Move selection");
        el("operation").value = "rotate";
        el("operation").onchange();
        el("apply").click();
        check(structure.atoms[1][2] === 1, "Rotate selection");
        let file, filename;
        const click = HTMLAnchorElement.prototype.click, create = URL.createObjectURL;
        try {
            URL.createObjectURL = blob => { file = blob; return create(blob); };
            HTMLAnchorElement.prototype.click = function () { filename = this.download; };
            el("download").click();
        } finally {
            HTMLAnchorElement.prototype.click = click;
            URL.createObjectURL = create;
        }
        check(filename === "structure.xyz" && parseStructure(await file.text(), filename).atoms[0][2] === -1,
            "Save coordinates");
        el("undo").click();
        check(structure.atoms[1][2] === 0, "Undo");
        clickAtom(0);
        check(selectedAtoms.size === 1, "Deselect after undo");
        document.title = "CHECK: OK";
    } catch (e) {
        document.title = "CHECK: " + e.message;
    }
})();
