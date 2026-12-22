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
        document.title = "CHECK: OK";
    } catch (e) {
        document.title = "CHECK: " + e.message;
    }
})();
