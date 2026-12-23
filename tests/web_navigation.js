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
        el("deselect").click();
        const points = () => viewer.modelToScreen(model.selectedAtoms({}));
        const mouse = (type,x,y,shiftKey=false) => document.elementFromPoint(x,y)
            .dispatchEvent(new MouseEvent(type, {bubbles:true, cancelable:true, clientX:x,clientY:y,view:window,shiftKey}));
        const shortcut = (key,options={}) => document.body.dispatchEvent(
            new KeyboardEvent("keydown", {key,bubbles:true,...options}));
        viewer.rotate(18, "y");
        viewer.zoom(1.1);
        viewer.render();
        const [a,b] = points();
        el("boxSelect").click();
        mouse("mousedown",Math.min(a.x,b.x)-12,Math.min(a.y,b.y)-12);
        mouse("mousemove",b.x+12,Math.max(a.y,b.y)+12);
        check(!el("marquee").hidden, "Box preview");
        mouse("mouseup",b.x+12,Math.max(a.y,b.y)+12);
        check([...selectedAtoms].join() === "0,1", "Box pick " + [...selectedAtoms]);
        const before = structure.atoms;
        mouse("mousedown",a.x,a.y);
        mouse("mousemove",a.x+30,a.y-12);
        check(Math.abs(points()[0].x-a.x-30)<1, "Drag preview");
        mouse("mouseup",a.x+60,a.y-24);
        const after = structure.atoms;
        check(before !== after && before[2] === after[2], "Commit selected group only");
        check(Math.abs(points()[0].x-a.x-60)<1 && Math.abs(points()[1].y-b.y+24)<1, "Screen plane");
        shortcut("z",{metaKey:true});
        check(structure.atoms === before, "Undo group drag");
        shortcut("Z",{ctrlKey:true,shiftKey:true});
        check(structure.atoms === after, "Redo group drag");
        el("undo").click();
        el("undo").click();
        check(!selectedAtoms.size, "Undo box");
        el("redo").click();
        check(selectedAtoms.size === 2, "Redo box");
        mouse("mousedown",a.x,a.y);
        mouse("mousemove",a.x+20,a.y);
        shortcut("Escape");
        mouse("mouseup",a.x+20,a.y);
        check(structure.atoms === before && Math.abs(points()[0].x-a.x)<1, "Cancel drag");

        clickAtom(1);
        check(el("redo").disabled && selectedAtoms.size === 1, "Clear redo on new selection");
        mouse("mousedown",b.x-10,b.y-10,true);
        mouse("mouseup",b.x+10,b.y+10,true);
        check(selectedAtoms.size === 2 && selectedAtoms.has(1), "Shift adds to selection");
        clickAtom(1);
        el("dx").focus();
        mouse("mousedown",a.x,a.y);
        mouse("mouseup",a.x+12,a.y+17);
        check(structure.atoms[1] === before[1] && structure.atoms[0] !== before[0], "Single drag");
        document.activeElement.dispatchEvent(new KeyboardEvent("keydown",{key:"z",ctrlKey:true,bubbles:true}));
        check(structure.atoms === before, "Keyboard focus after drag");
        const report = {schema:"qrobot.structure.v1", atoms:[["C",0,0,0],["O",1,0,0]],
            cell:[[4,0,0],[0,4,0],[0,0,4]], quantities:{force:{forces:[[0,0,1],[0,0,0]]}}};
        load(JSON.stringify(report),"forces.json");
        el("arrows").click();
        check(arrowShapes.length === 1, "Force overlay");
        clickAtom(1);
        el("freeze").click();
        check(structure.flags.join() === "TTT,FFF", "Fix selected");
        const fixedFile = exportGeometry(structure);
        check(parseStructure(fixedFile.text, fixedFile.name).flags[1] === "FFF", "Save flags");
        el("release").click();
        check(structure.flags[1] === "TTT", "Free selected");
        el("undo").click();
        check(structure.flags[1] === "FFF", "Undo constraints");
        el("operation").value = "move";
        el("operation").onchange();
        el("dx").value = "0.2";
        el("apply").click();
        check(!arrowShapes.length && el("results").hidden, "Clear stale forces");
        const rows = [{directory:"runA", status:"incomplete", warnings:[], diagnostics:[], sigma0_eV:-3},
            {directory:"runB", status:"converged", warnings:[], diagnostics:[], sigma0_eV:-10,
             structure:{name:fixedFile.name,text:fixedFile.text}}];
        await readFile(new File([JSON.stringify({schema:"qrobot.summary.v1",runs:rows})],"runs.json"));
        check(el("batch").open && el("batchRows").children.length === 2, "Summary table");
        el("batchHead").querySelectorAll("button")[2].click();
        check(el("batchRows").firstChild.firstChild.textContent === "runB", "Numeric sort");
        el("batchFilter").value = "converged";
        el("batchFilter").dispatchEvent(new Event("input"));
        check(el("batchRows").children.length === 1, "Filter status");
        el("batchRows").querySelector("button").click();
        await Promise.resolve();
        check(!el("batch").open && structure.flags[1] === "FFF", "Open row");
        document.title = "CHECK: OK";
    } catch (e) {
        document.title = "CHECK: " + e.message;
    }
})();
