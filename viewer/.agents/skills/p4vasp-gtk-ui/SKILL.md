---
name: p4vasp-gtk-ui
description: Diagnose or change the p4vasp interface (V2 GTK4 panels on branch gtk4, or 1.x GTK3 applets on p4vasp-py3) while checking the displayed result.
---

# p4vasp UI changes

First check the branch. On `gtk4` the interface is V2 (GTK4 + libadwaita, `lib/p4vasp/gtk4/`); on `p4vasp-py3` it is 1.x (GTK3 adapter `p4vasp.gtk3`, Glade resources `data/glade2/`, applets), described in `doc/GTK3-migration.md`.

- V2: read `doc/GTK4-migration-plan-zh.md` for the panel's batch note. Locate the page class, its wiring in `window.py` (actions, menu, Ctrl+K search entry) and its `tr()` strings (`data/i18n/*.json`, all 11 languages). Test with `test/gtk4_harness.py` under Xvfb and `gtk4-broadwayd`; take screenshots with `screenshot()`.
- 1.x: locate the Glade resource, GTK3 adapter, applet and toolbar or menu wiring; old import names may forward to `p4vasp.gtk3`.
- Reproduce the reported behavior where a display is available. For missing or collapsed controls, inspect packing, allocation and initial values. A page can build while a control remains hidden.
- Preserve unrelated actions and state when removing or moving a button. Distinguish a menu item, a shortcut and the page that implements it.
- Keep test scope clear: a synthetic GUI test does not verify scientific calculations.

Describe the resulting behavior and the exact checks that ran. Do not claim the visual layout is fixed based only on syntax or imports.
