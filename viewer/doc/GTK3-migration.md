# GTK3 runtime migration

> Branch `gtk4` (2026-12-14): this document describes the 1.x GTK3 interface, which was removed from this branch and is kept on `p4vasp-py3`. Only the last section, “V2 (GTK4, `gtk4` branch)”, describes code on this branch; the plan is `doc/GTK4-migration-plan-zh.md`.

## Settings menu for element data (2026-12-01)

Removed the legacy File → Save Settings resource item and its unused signal
callback. Normal File/Save and the existing setup.xml core read/write methods
remain. The menu regression checks absence of the old action and presence of
normal Save; startup-preview editing checks actual File/Save behavior.

`p4v.py::createHelpMenu` inserts Settings (General, Elements) immediately before About (formerly Help; 2026-12-10).
`show_settings` reuses one `gtk3/element_table.py::ElementSettings` window until
it closes, then clears its reference. It hosts the same ElementTable, editor and
ResourceStore personal overlays. Closing it also closes child editors; the
model, applet and unfinished Models inputs remain in the main window.
The dialog uses the existing monitor-bounded sizing and fitted periodic grid.
No Glade adapter or resource changes are needed. Models still uses models.glade,
but now has five lazy model tabs and no element-data tab/import/store.

`testPeriodicFitGtk.py` activates the real Settings menu, checks ordering and
reuse/close/reopen, fits both grids across resize/maximize, saves a temporary
element override and checks it after reopening while retaining the selected
single atom. Screenshots: `/tmp/p4vasp-settings-{menu,periodic}.png`.
Models lazy/smoke and resource-hub tests now check the five-tab layout;
element-editor/POTCAR regressions retain the existing persistence coverage.

## Structure toolbar wrapping without overflow (2026-12-01)

`StructureWindowControlApplet.createViewTools` reuses the Glade actions and adds
the existing custom controls to nonhomogeneous ToolItems. Rows have
`show_arrow=False`; a small Toolbar width-request override allows the window to
shrink below the unwrapped row width. The idle layout measures each item and
repartitions controls in order into as many rows as needed. Empty rows stay
hidden across show_all; each axis rotation pair remains a single item.
This applies to startup preview, Show, Measure and hosted Control/Build.

`testMeasureGtk.py` checks all 20 mapped items and row-relative bounds at one,
two and three rows and a narrower split, with no arrow policy. Screenshots use
GTK widget drawing and cover the three normal layouts. It also checks
returning to a single row and existing editing/navigation. The POTCAR toolbar
regression, preview, Show and compact hosted-panel checks cover neighboring flows.

## Local POTCAR generation (2026-12-01)

`p4v.py` dispatches `pp`/`potcar` to `potcar_cli.py` before GUI imports. The
stdlib-only `potcar.py` handles library discovery, strict species order, personal
choices, PAW header checks and atomic exact-byte output. `data/resources/potcar.json`
stores the dated standard-DFT recommendation; ResourceStore adds `potcar` to its
personal field-overlay resources. Source libraries remain outside bundled `data/`
and are ignored by Git. No optional scientific dependency is introduced.
Discovery now uses version folders under `database/`, initially `database/potpaw_PBE.64/`
with a tracked README. The former missing `database/potcars` and `database/6.4` saved paths and their
preferences remain compatible with that new location. Version-labelled library
contents remain ignored; labels are not release verification.

The frame still loads `frame.glade` through the GTK3 adapter; the File generation
entry is removed. `StructureWindowControlApplet.createViewTools` inserts a
POTCAR ToolButton at the end of the toolbar, shared by startup preview,
Show and hosted Control/Build. Its callback resolves the view's own system,
then `prepare_for_system` plans from the full initial structure and local source
URL, never the process cwd. `generate_from_view` writes beside that source and
opens `PotcarSummary`: copyable Grid cells for species/count/potential/ENMAX/ZVAL/
valence totals, with library label and max ENMAX. ENMAX is not an INCAR change.
Identical output is not rewritten; a different existing output has an asynchronous
replace/cancel confirmation and a changed-output check before replacement.
Wrapped summary labels receive a one-time post-allocation size correction.
`IncarApplet.createPanel` retains its advanced `PotcarDialog`, with source and
output selection. `gtk3/element_table.py::ElementEditor`
embeds the shared library/variant selector, read-only ZVAL/ENMAX and saves its
preferences with the element settings. A failed preference save rolls back the
other element edits. No Glade resource or adapter changes are required.
The element selector uses mutually exclusive ToggleButtons in a wrapping FlowBox,
with the current variant highlighted; switching buttons updates metadata only,
and the existing Save button persists the choice. The generator dialog retains
its per-species dropdowns. The GTK regression checks six variant buttons at
520/420 px requested widths and that button changes alone do not write settings.

Run `test/testPotcar.py` for synthetic-library and headless CLI checks, and
`test/testPotcarGtk.py` for actual preview/Show toolbar and INCAR activation, source-directory output,
summary/overwrite handling and personal-default save/reopen/rollback. The latter captures
`/tmp/p4vasp-potcar-{summary,generator,element}.png`. Existing ResourceData, PersonalData,
ElementData and PersonalDataGtk tests cover the affected settings path.
See [POTCAR usage](potcar-zh.md). Windows/macOS have not been validated.

## Compact hosted model panels (2026-12-01)

Control and Build still load `swincontrol.glade` and `builder.glade` through the
GTK3 adapter. Their `compactHostedPanel` hooks reparent the existing wired widgets
using `gtk3/model_panels.py`: FlowBox rows wrap actions, short entries avoid fixed
wide tables, and Control's outer GtkTable is replaced by a vertical Box so
height-for-width requests propagate. The hooks also handle already initialized
applets and run once per instance. Standalone applets retain their original layout.
`Frame.packAppletPanel` uses vertical-only scrolling for the hosted sidebar.
Build's table uses compact columns and six significant display digits; starting
an edit restores the full stored value, without rounding structure coordinates.
Its text editor wraps lines. Existing callbacks and shared-model ownership remain.

`test/testModelPanelsGtk.py` exercises real toolbar activations at three sizes,
widget bounds, scrollbar policies, cell and sphere controls, Build flags/add/remove,
text/table switching and full-precision edits with synthetic input files. It saves
Control/Build screenshots under `/tmp`. `testMeasureGtk.py` waits for allocation
and allows the shared model toolbar to use as many rows as needed for its width.

The Python GUI uses PyGObject with GTK 3. The `p4vasp.gtk3` package centralizes
GTK3 widgets, GLib callbacks, GDK helpers, and the resource/table adapters.
Startup and diagnostics no longer request PyGTK 2.

## What changed

- Replaced the GTK1/GTK2 plotting implementations with a shared GTK3 backend in
  `p4vasp.piddle.piddleGTK3`. Cairo image surfaces replace GdkPixmap/GdkGC;
  GTK's `draw` signal paints graphs, and PangoCairo renders text, including
  rotated labels. Plot resizing, keyboard zoom, pointer interaction, and
  background-buffer restoration use GTK3 APIs.
- Applets import the GTK3 runtime explicitly. Old `gtk`, `gobject`, `pango`,
  GTK1 graph, and PIDDLE GTK backend import paths forward to GTK3 for compatibility.
  They contain no GTK2 drawing implementation.
- Fixed table-model insertion/deletion/update propagation, empty models, phonon
  label editing, and selective-dynamics checkbox refreshes.
- Fixed resource loading for frame labels, notebook tabs, slider adjustments,
  menu defaults, numeric properties, progress-bar orientation, and widget sizes.
- Fixed graph event coordinates, repeated canvas initialization, lattice-entry
  callback reentrancy, and outdated file-export and text-buffer calls.
- Added the Cairo bridge dependency to the Ubuntu installer and build checks.

Existing `data/glade2/*.glade` files remain the layout source. The Python resource
loader creates GTK3 widgets directly; libglade and GTK2 are not dependencies.
GTK3-supported deprecated widgets such as GtkTable are still accepted by this
loader. This is a GTK3 runtime migration, not a GTK4 port or a wholesale UI redesign.
Historical generated documentation is not rewritten.

Ordinary Show now uses the shared GTK/Cairo structure canvas (2026-11-26).
FLTK/OpenGL remains for dedicated volume, STM and model previews;
the separate GLUT k-point viewer also remains. Native dependencies are retained.

### macOS Quartz event ownership (2026-11-03)

The main GUI calls `p4vasp.gtk3.macos.configure_event_loop()` before native
initialization. On Quartz only, it sets the process-local
`P4VASP_GTK_QUARTZ_EVENT_LOOP=1` flag. Native `VisCheck()` still executes queued
window commands and calls `Fl::flush()`, while GTK owns Cocoa event dequeueing
and forwards non-GTK events to AppKit/FLTK. Independently polling `Fl::check()`
would consume GTK keystrokes before GDK translates them. Standalone native
callers without this flag keep the FLTK loop. Do not set the flag for a native
standalone program without a running GTK Quartz event loop.

At the end of startup, `present_startup()` activates the terminal-launched
macOS application through AppKit and presents the main GTK window once. It
needs neither PyObjC nor Accessibility permission. Other display backends skip
these helpers. This change requires rebuilding the native extension.

Focused desktop check on macOS:

```bash
PYTHONPATH=lib P4VASP_HOME="$PWD" .venv-macos/bin/python3 test/testMacQuartzInput.py
```

This posts Cocoa events only to its own windows and checks activation, actual
SMILES typing/deletion, a second entry, native Delete delivery, and returning
to GTK. `--legacy` disables the bridge and is expected to fail at text input.
It does not validate physical keyboard layouts, input methods, or chemistry.

## Dependencies and launch

On Ubuntu/Debian:

```bash
sudo apt-get install python3-gi python3-gi-cairo python3-cairo gir1.2-gtk-3.0
bin/p4v.sh
```

The existing macOS bootstrap installs GTK3, PyGObject, and py3cairo. This migration
was exercised on Linux; macOS execution has not been verified in this session.

## Verification

The main frame footer (`frame.glade` → `FrameMessageDriver` →
`gtk3/daily_status.py`) uses the local date to look up the read-only bundled
SQLite schedule. Dates outside the schedule use the JSON rotation. The footer
refreshes once a minute while idle and preserves task and error messages. Its
tooltip shows the scheduled date, source details, and reflection question.
Run `test/testDailyStatusGtk.py` with the same environment and display as the
GTK checks below to check calendar lookup, footer layout, and status priority.

The Vibrations toolbar entry (2026-11-07) loads `vibrations.glade` and
`VibrationsApplet`, whose page uses a GTK/Cairo 3D projection, independently of
the native FLTK Show window. ASE parsing/thermochemistry runs in a short-lived
scientific worker. Selecting Ideal gas opens a bounded, scrollable parameter dialog;
confirmation starts the calculation and confirms the displayed mode selection.
The mode preview now draws skew-cell lattice edges and display-only X/Y/Z
replicas (1..5, up to 12000 displayed atoms), wraps only a display copy of
equilibrium positions, and discovers bonds across displayed neighboring cells.
Replicas move in phase; thermochemistry and POSCAR export use only original atoms.
`viewer_style.py` shares covalent radii, element colors and bond defaults with
the Show applet and molecular previews. Native primitive resolution defaults
to 32 and the structure drawer honors that default; rebuild the native extension
on each target machine for this quality change.
The frequency table has only Mode/cm^-1/Type columns; checkbox selection is
removed. A homogeneous two-column Gtk.Grid organizes three rows: preview/modes,
Cell and playback/Scale and export, then thermochemistry parameters/results.
Horizontal separators and an input-pass-through vertical overlay separator align
all six cells. FlowBox controls wrap within their cells; the old Paned,
responsive orientation callbacks and thermochemistry Expander are removed.
Parameters remain visible. `thermo_result.py` provides a compact four-column
result table (energy item, equation, eV, kJ/mol), single-line headings, bold correction
and entropy explicitly per K. The page removes the nested result-card border;
its actual ASE version remains in the title. Result cells open read-only Entry
text selectors on click, supporting native clipboard copying without model writes. Policy/mode provenance stays in
exported data. Dependency hints remain available before loading data.
The selected mode caption is a top-left, input-pass-through Gtk.Overlay child
over ModeView; it no longer occupies a separate row. Calculation completion reveals the result after
layout; invalidation clears it. Harmonic calculations use all
positive modes; gas selection remains in the parameter dialog.
The frequency policy is fixed: positive modes below 50 cm^-1 use 50, all
imaginary modes are excluded, and stationary-point labels do not gate calculation.
The floor/tolerance entries are removed. Gas mode selection reduces vibrational
slots by the excluded imaginary-mode count and requires review.
Result export creates a JSON/Python pair through `thermo_replay.py`; the script
recalculates with ASE independently of GTK/p4vasp and source files. Timers stop on unmap/destroy, pending workers are cancelled,
and display offsets do not mutate the active system. Focused checks:

```bash
PYTHONPATH=lib:src P4VASP_HOME="$PWD" .venv-ase/bin/python test/testVibrations.py
PYTHONPATH=lib:src P4VASP_HOME="$PWD" .venv-ase/bin/python test/testThermoReplay.py
PYTHONPATH=lib:src P4VASP_HOME="$PWD" /usr/bin/python3 test/testVibrationsGtk.py
```

The first requires the optional ASE environment, the second the GUI/native
environment and a display. Both use synthetic frequency tables; see
[the usage guide](vibrations-zh.md) for scientific scope and input conventions.

Run from the checkout root with the compiled cp4vasp extension available:

```bash
PYTHONPATH="$PWD/lib:$PWD/src" P4VASP_HOME="$PWD" /usr/bin/python3 test/test.py
PYTHONPATH="$PWD/lib:$PWD/src" P4VASP_HOME="$PWD" /usr/bin/python3 test/testGtk3.py
/usr/bin/python3 test/run_gtk3_smoke.py
```

The GUI checks require a display (a desktop session or `xvfb-run`). They cover all
40 Glade resource files, Cairo/Pango drawing, resize and zoom, model notifications,
and lattice callbacks. The applet smoke runner uses a synthetic structure and an
empty in-memory database; it tests initialization, not scientific result accuracy
or database connectivity. It does not write user calculation files.

The optional `--include-glut` check also opens the separate k-point viewer.
As of 2026-11-25, the Linux/WSL XWayland context mismatch is repaired: this GLUT
renderer selects GLX when DISPLAY exists, unless PYOPENGL_PLATFORM is explicitly
set. This does not change GTK's backend or the native Show renderer. The default
smoke suite still excludes GLUT so that it does not require optional GLUT/GLU.
Run test/testKpointsViewerGtk.py in the same environment for real X11
WM_DELETE_WINDOW, Escape, reopen and GTK responsiveness checks; it uses a
synthetic cell and requires libX11. It does not validate scientific k-point paths.
macOS and Windows closure behavior remains unverified for this change.

Migration reference: [GTK's GTK2-to-GTK3 migration guide](https://docs.gtk.org/gtk3/migrating-2to3.html).

## Native structure selection regression

After rebuilding the native extension, the Shift + left-drag selection check
can be run separately with a working display:

```bash
/usr/bin/python3 test/run_box_selection.py
```

It compiles a native test using the build's object files and exercises synthetic
FLTK events against an actual OpenGL structure window. It requires g++,
fltk-config and Python development libraries. It checks toggle rectangle
selection, periodic images, hidden/occluded atoms, idle-Escape clearing, drag cancellation, camera views,
and legacy Space/rotation controls. It does not use the separate GLUT viewer
or validate scientific calculations.

## Native Show stroke and lighting quality (2026-11-08)

`VisFLWindow` prefers an available multisample visual and falls back to the
existing RGB/double/depth visual. `VisNavDrawer` honors the antialias toggle,
uses softer ambient/diffuse/specular lighting, and retains native selection and
camera transforms. Cell outlines share the 1-pixel default with ModeView.
`VisStructureDrawer::drawCell()` blends alpha coverage while temporarily disabling
multisampling for line rasterization (needed on the tested llvmpipe driver),
then restores GL attributes before opaque spheres/bonds. Rebuild the extension
on the target device and restart the application.

Focused actual pixel/state regression (synthetic skew cell, display required):

```bash
PYTHONPATH=lib:src P4VASP_HOME="$PWD" /usr/bin/python3 test/testShowQuality.py
```

This compares smoothing off/on and checks preserved coordinates/camera/bond
state plus the default stroke after reopening. On the tested Linux Mesa driver,
line intermediate-gray levels changed from 0 to 45 and the visual had 4 samples.
This is local-driver evidence, not a guarantee for every graphics device.

### Thermochemistry energy endpoints (2026-11-08)

Frequency loading fills E from ionic step 1. The energy entry's Open OUTCAR
button uses the same cancellable worker with action `energy` to read the last
ionic step from a separate file, leaving frequency data unchanged. The p4vasp
parser reads sigma->0 from completed FREE ENERGIE ionic summaries, excluding
electronic SCF iteration energies even when ASE would return them. Reduced
fixtures without summary headings remain supported; TOTEN fallback is labeled. Reports/replay retain energy provenance;
changing frequency source clears/refills the entry, while cancelling/failing an
energy-only load preserves the previous result. No new process type or native
extension changes are needed.

## Uniform main sidebar (2026-11-09)

`frame.glade` defines the nine ToolButtons; the GTK3 adapter loads file icons
at source size and legacy stock icons at theme-dependent size. Frame.createFrame
normalizes only this toolbar: 32-pixel aspect-preserving icon canvases, themed
stock replacements with fallback, transparent theme padding trimmed, and a
persistent Gtk.SizeGroup(BOTH) for equal button dimensions. Menu icons and
other applet toolbars are unchanged.

The frequency page now uses the homogeneous grid described above, superseding
its former deferred orientation changes. The GUI regression measures all nine
button/icon allocations and alternates narrow/wide sizes while checking equal
cell widths, matching row heights and frequency-table bounds.

## XDATCAR trajectory playback (2026-11-13)

`getSystem` dispatches XDATCAR to XdatcarSystemPM, not PoscarSystemPM.
`xdatcar.py` indexes validated frame offsets and parses individual frames through
Structure's POSCAR reader; no ASE dependency or all-frame geometry cache.
Initial/final are independent snapshots. Repeated complete headers allow
per-frame cells; keep the source file unchanged while open.

The existing frame.glade Control ToolButton and swincontrol.glade resources load
through the unchanged GTK3 adapter. StructureWindowApplet defaults XDATCAR to
its full structure sequence. StructureWindowControlApplet labels it XDATCAR
trajectory, switches single-frame endpoint views back to the sequence on step/play,
restarts from the beginning at the end, and avoids duplicate playback timers.
System changes/destruction stop the timer. XML trajectories retain their existing
sequence semantics; no native renderer/binding changes.

Focused checks: `test/testXdatcar.py`, `test/testXdatcarGtk.py` with PYTHONPATH=lib:src
and P4VASP_HOME set to the checkout. The latter exercises real Frame/native viewer,
CLI, File/Open, endpoints, timer progression and normal POSCAR return. Optional
user XDATCAR samples are read only, not included in Git.

## Drawing value semantics (2026-11-14)

PIDDLE Color and Font now implement Python 3 value equality, used by GTK3/Cairo
transparent-color checks and PS/PDF state caching. Color compares exact RGB
components and retains its tuple hash; the old weighted __cmp__ is not used as
an equality or ordering rule. Color/scalar division forwards to its existing
__div__ implementation. Scalar/Color remains unsupported through Python 3
operators; legacy explicit methods remain available.

Font equality uses face/size/bold/italic/underline; hashing uses the same fields,
so a mutable fallback-face list is unhashable. No sorting order is introduced.
Class names, instance fields, constructors and read-only attribute behavior
are retained; protocol-2/current pickle roundtrips passed, but historical user
XML sessions were not validated. Focused checks: test/testDrawingValues.py and,
with a display, test/testDrawingValuesGtk.py.

PS/PDF file output was repaired in the subsequent byte-output batch below.
No new third-party dependency or native rebuild is needed.

## PS/PDF byte output (2026-11-14)

The existing Graph export dialog still loads graphwindow.glade through the GTK3
adapter and dispatches Export.exportPS/exportEPS/exportPDF. A small internal
piddle/fileio.py buffers legacy Latin-1 strings into bytes, keeping PDF offsets
byte-based; paths are written in binary mode and closed by the exporter. Caller
binary streams stay open. StringIO remains a legacy in-memory text view; actual
text-file streams are rejected to avoid encoding/newline corruption. PathLike
PDF paths are supported. Prefixed binary streams retain correct absolute xrefs.

PS finalization state is restored even on encoding errors. Serialization happens
before opening a target path, so serialization errors do not truncate an existing
file; this is not an atomic-write guarantee against disk errors. PDF page streams
use actual byte lengths; optional zlib/ASCII85 compression uses standard-library
byte APIs. Existing old image/PIL helpers are not modernized by this change.

Focused checks: test/testVectorExport.py and test/testVectorExportGtk.py.
Tests validate xref/startxref, object/stream offsets, decompress content, multiple
pages, ownership and failed serialization. Actual DOS dialog output was verified
for PS/EPS/PDF without modifying DOS samples. No external PS/PDF renderer is
available here: signatures/structure/decoded streams are checked, not visual
rendering by an independent reader. Unicode file paths are supported; arbitrary
Unicode font embedding and historical image branches remain outside this batch.

## Remaining graph formats (2026-11-14)

The existing graphwindow.glade export dialog and Export dispatch were exercised
for DATA/AGR/FIG/SVG as well as PS/EPS/PDF. DATA and AGR implementations are
unchanged: tests compare numeric output at the existing formatting precision
and parse exported AGR using the project reader; this is not a lossless-double
or external-Grace rendering guarantee.

FIG custom RGB values are explicitly converted to integers before hexadecimal
formatting, font names accept case variants, and owned UTF-8 output files close
on write errors. SVG uses matching UTF-8 declaration/output, SVG/XLink namespaces
and no obsolete external DTD. Text and style attributes are XML-escaped. Font
fallback construction no longer mutates read-only Font objects and retains all
fallback faces; default family is the CSS generic sans-serif. Save entry points
share the same output implementation. Neither exporter gains a new dependency.

Focused test/testOtherGraphExports.py covers numeric roundtrips, SVG Unicode/XML,
font-state preservation, FIG records and file ownership. Actual DOS dialog tests
now cover all seven formats. The local GdkPixbuf SVG loader independently
rendered exported DOS and its PNG was inspected; no new renderer was installed.
External Xfig/Grace readers, arbitrary FIG Unicode fonts/images, full SVG image
branches and cross-platform rendering remain unverified.


### Legacy SQL import boundary (2026-11-14)

DBApplet remains the Resources entry. Its module and CommitApplet no longer
import db/SQLSystemPM eagerly: legacy constructors load getDatabase, and legacy
result selection loads SQLSystemPM. Class/module names, Glade files, registration
and saved-profile handling remain intact. Do not remove Commit registration based
on its hidden menu: profiles and Windows hidden-import collection use it.

`test/testLegacyDatabaseIsolation.py` checks full Frame/factory/Resources startup
with SQL imports blocked, synthetic legacy XML constructors, and a synthetic
selection callback in fresh GTK processes. No user database is connected. This
is not full legacy SQL/session acceptance; pysqlite2 remains an unresolved legacy
requirement. Local imports may still be collected by packaging, so this change
makes no bundle-size or SQL-driver removal claim.


### Removal of Glade 1 resources (2026-11-14)

The obsolete data/glade tree and util.loadGlade_old were removed after a
per-file audit. data/glade2 and util.loadGlade remain the supported runtime
entry; no layout replacement or adapter search-order change was made.
External plugins using loadGlade_old must migrate their resources/calls; there
is no alias pretending that old layouts can be loaded unchanged by GTK3.
The deleted originals remain in Git history.

The resource test now goes through util.loadGlade and separately resolves and
decodes file icons with the actual GTK3 adapter/GdkPixbuf. All 43 current layouts
and 124 file-image references passed locally; the nine GTK tests and 33 applet
startup checks passed. This does not validate external plugins or all scientific
workflows. Windows GUI spec still collects data recursively; this source tree
no longer contains the removed directory, but no new bundle was built.


### Models: defer unopened tab construction (2026-11-14)

ModelsApplet initially constructs only SingleAtomPage. Stable notebook hosts
preserve tab labels/order and the bulk ScrolledWindow. GasPhasePage, BulkPage
and SurfacePage are created on their first switch-page signal and retained
for the applet lifetime. Show the host too, including a dynamically created
viewport. GasPhasePage refreshes in its constructor; revisit refreshes once,
while keeping the existing selected-molecule edit-preservation behavior.
No asynchronous GTK widget creation or scientific formula changes are involved.
First access to a tab still pays its construction cost.

A real-GTK regression uses a temporary XYZ/resource library to verify zero
hidden constructors/scans initially, one scan on first gas entry, refresh after
adding a file, and retained charge/bulk/surface edits without reconstruction.
The smoke check now selects tabs before accessing their deferred contents.
Local seven-sample initUI measurements (warm median of the final six) changed
from 13.126 ms to 5.157 ms. These exclude imports, full startup/rendering and
large-library latency; they are not an overall application speed guarantee.

The existing testBulkGtk workflow reached its final compact-window assertion
but failed at 532x409 against 480x320. The unchanged baseline reproduced exactly
the same dimensions. Earlier build/preview/save assertions passed, but the
whole test is not counted as passing; the compact-layout issue remains open.
The separate lazy bulk offscreen screenshot was inspected successfully.


### Local chat-context clipboard action (2026-11-14)

Update 2026-12-10: this is now the sidebar page **AI chat**
(`p4vasp.applet.ChatContextApplet`, `gtk3/chat_context.py::ChatContextPage`,
`data/glade2/chat_context.glade`), embedded like Vibrations, with Refresh and
Copy buttons; its menupath adds Edit / AI chat. The old dialog and the
Edit / Copy for ChatGPT... item are removed. The text below is the original note.

Frame.createFrame adds Edit / Copy for ChatGPT... using the existing menu builder;
no Glade layout or left-toolbar item is added. The callback uses repository
findActive (never creates a Show applet), snapshots the active system's Show
source sequence/index when available, otherwise INITIAL_STRUCTURE. It does not
copy wrapped/hidden/replicated rendering data or auxiliary model/frequency previews.
The p4vasp.chat_context helper summarizes composition/count/physical cell vectors;
normalization uses a private copy, preserving the snapshot and input flags.

The GTK3 dialog uses the shared screen-fitting helper, read-only preview, two
unchecked inclusion options and native clipboard. INCAR is loaded only on opt-in;
full POSCAR uses the existing writer with all source atoms. Character count is
shown without a fabricated token estimate. No network client, API key, browser
launch or external dependency is introduced. This is manual context preparation,
not an AI session or a complete VASP input export.

Four focused helper tests and the real Frame/menu/GTK clipboard test cover source
frame selection, scaling/flags preservation, omitted coordinates, inclusion options,
lazy INCAR and unchanged input. Offscreen dialog content was inspected on a test
white backdrop; the test does not establish Windows/macOS clipboard behavior.


### Vibration mouse navigation follows Show (2026-11-17)

The Vibrations toolbar/Structure menu still opens vibrations.glade through
VibrationsApplet and gtk3.vibrations.VibrationsPage; its embedded ModeView has
no new layout or native-window dependency. Navigation now follows
src/VisNavDrawer.cpp: left rotates, Ctrl-left spins around the screen normal,
middle pans, right horizontal drag applies exp(0.005*dx) zoom. Rotation uses
the column-major makerotmat4 signs/composition from vecutils.cpp, accumulated
as a matrix rather than constrained yaw/pitch; each drag derives from the
press snapshot, independent of intermediate motion-event count. Pan follows
Show's orthographic width sensitivity and rotates with the camera.

Wheel zoom remains a preview shortcut; smooth vertical deltas are supported,
horizontal scroll is not misinterpreted as zoom-out. Release/grab-loss ends a
drag. Zoom retains the preview's existing safety bounds. Fit resets pan/zoom,
while animation/mode changes preserve navigation. Shift-left is reserved for
Show's editing selection and does not rotate this read-only preview. Native
Show itself, source geometry/mode normalization and scientific exports are
unchanged; projection/lighting may still differ between the two backends.

Run `test/testModeViewNavigation.py` with the GUI interpreter/display. Five
actual GTK signal tests use native createrotmat3da coefficients as a rotation
oracle, exercise modifiers/pan/right-zoom/release/grab/scroll and render a
synthetic scene without changing its data. testVibrationsGtk additionally checks
pan retention while playing and selecting another mode. On this Linux/WSL run,
its complete synthetic regression passed but logged two alloc_needed draw
warnings; those screenshots are not used as full-layout evidence. The separate
navigation rendering was inspected. No physical mouse session on native Show,
macOS/Windows run, native rebuild or Windows EXE rebuild was performed.


### Hydrogen ball size (2026-11-17)

viewer_style.ball_radius applies a 1.5 multiplier only to H visual radii.
The native covalent_atomtypes copy changes radius, preserving covalent and the
shared element catalog; Show/molecular preview use that copy. ModeView keeps
unscaled radii for periodic bond discovery and separate ball_radii for drawing.
Other elements and global size controls are unchanged. No native rebuild or
Glade change is required; the existing Windows EXE does not include this update.


### Renamed frequency OUTCAR routing (2026-11-17)

SystemPM.getSystem recognizes OUTCAR, OUTCAR_* and OUTCAR-* basenames case-insensitively,
so OUTCAR_freq is routed to VibrationSystemPM instead of PoscarSystemPM.
The frequency page already passes any explicitly selected path to its reader;
no parser/layout change or sibling-file guessing is added. Invalid frequency
content still raises its original error rather than falling back to POSCAR.
The GUI regression uses OUTCAR-freq for real CLI/File/Open and OUTCAR-frequency
for compact frequency-dialog loading, continuing animation/export/thermochemistry checks.


### Native interactive detail reduced to about 70% (2026-11-21)

Control uses StructureWindowControlApplet / StructureWindowApplet and the same
FLTK/OpenGL StructureWindow as Show; its Glade/GTK3 controls are unchanged.
StructureWindow sets the native default primitive resolution to the shared
viewer_style.INTERACTIVE_PRIMITIVES_RESOLUTION (22, formerly 32) before creating
drawers. Native VisStructureDrawer.init reads that default during first GL init,
so setting a drawer's resolution before init would be overwritten. A fixed value
avoids compounding the reduction when more native windows open. This also applies
to previews that use StructureWindow; Cairo ModeView is unaffected.

22/32 is about 69% of the segment count; sphere stacks fall from 20 to 13, giving
about 45% of the previous sphere tessellation. Cell stroke width/antialiasing,
lighting, atom/bond radii and scientific data are unchanged. This is not an FPS
measurement or a guarantee of 70% perceptual quality. Independent image-export
quality settings are unchanged; raw native screenshots reflect live geometry.

Native Show quality/state/reopen and actual Control XDATCAR navigation/playback
checks pass on this Linux/WSL device, with reduced-detail screenshot inspected.
Fourteen headless export tests pass. No native rebuild is necessary for the Python
default change; no macOS/Windows acceptance or new EXE build was performed.


### ASE Surface page (2026-11-22)

Models toolbar / ModelsApplet / models.glade / GTK3 adapter retains its five
notebook hosts; tab 3 is now a lazily created, scrolled SurfacePage. Neighboring
Bulk/gas/data pages remain lazy and retain settings. The page uses existing
compact file/folder dialogs, InstallHint and shared native model preview.
Fixed atoms are marked using preview-only rings; shared preview selection is
cleared before each new model to avoid leaking markers to Bulk/gas previews.

surface_geometry.py validates requests and invokes ASE metal presets or build.surface
in a SurfaceTask, reusing BulkTask's isolated, bounded/cancellable transport.
Only the worker imports ASE. Custom Miller indices refer to the input cell,
with no conventional-cell conversion. Equivalent-layer count and geometric layer
groups are distinct; vacuum is per side. Replace old constraints with bottom
geometric-layer FixAtoms; stable species grouping keeps POSCAR flags/metadata
aligned. Preserve original bulk/files. Save to a new folder as POSCAR and
surface.json plus rebuild_surface.py/.sh. surface_replay.py embeds the same geometry
core and portable custom bulk input in standalone Python (ASE only). Bash invokes
p4v --surface-replay through surface_cli.py before GTK/native imports, reusing
the bounded scientific worker. Both create new folders and preserve constraints;
these are final construction recipes, not camera history or complete VASP inputs.
Frozen GUI specs include raw geometry/metrics helpers for source embedding;
Windows artifacts still require a target-machine build and verification.

Windows model_worker gains --surface, spec includes geometry/constraints and
future frozen checks exercise surface build/preview/save. These are source/spec
preparations, not a Windows acceptance or new EXE build. No new dependencies or
library version changes; ASE catalog source references were updated.

Focused verification: test/testAseSurface.py with the ASE interpreter checks all
presets, physical Cu(111) plane spacing/vacuum, fixed masks, custom/negative Miller
indices, CIF/species sorting, portable input and worker protocols. With GTK/display,
test/testSurfaceGtk.py exercises actual worker responsiveness, source buttons,
fixed-layer native preview, save/no-overwrite, invalidation and synthetic
cancel/explicit page-destroy behavior. Tests use temporary inputs; full application
shutdown cancellation and Windows/macOS runtime remain unverified.


### Slab Center / Bottom placement (2026-11-22)

SurfacePage adds grouped, button-style radio controls within the existing grid.
Center uses the ASE geometric-bounds convention along z. Bottom translates to
min Cartesian z=0.1 Angstrom, keeping the cell and total vacuum fixed. Both
worker generation and local repositioning use the same scalar offset helper;
existing results are repositioned on private Structure copies without ASE in GTK,
rebuilding a slab or rereading input files. Retain atom order/flags/layer metadata.
Use the existing POSCAR writer's header/flags and 17-digit numeric rows locally
to avoid Direct-coordinate round-trip drift at 0.1 Angstrom; no global writer change.

Summary/JSON distinguish actual bottom/top gaps and placement. The input vacuum
remains half the total empty space; its Bottom label says Half total vacuum.
An insufficient gap is rejected instead of enlarging the cell. Live previews
refresh and default to a side view with cell lines. StructureWindow.fitToStructure
now has opt-in include_cell=True bounds; ordinary Show/Control defaults stay
atom-focused. Shared previews explicitly reset cell visibility between models.

ASE tests independently compare recentering with Atoms.center(axis=2), plus
cell/distances/masks/idempotence and low-vacuum rejection. Real GUI tests verify
buttons, labels, live preview and saved 0.1-Angstrom coordinates/metadata. Native
Show's antialias pixel probe initially returned [0,0]; without altering rendering,
baseline and current rechecks both returned [0,45]. Treat that as an observed
capture-timing limitation, not a new antialias fix. No Windows/macOS build or
full application shutdown acceptance was performed.

### Personal element data (2026-11-22)

Settings → p4vasp data hosts the Python `ElementTable` in a separate window
(as of 2026-12-01; no XML layout change). `ResourceStore` overlays personal field patches in
`~/.p4vasp/resources/{periodic,incar}.json` onto bundled defaults; explicit
root-only stores retain direct editing for isolated tools/tests. Table saves
never touch bundled files. `getAtomtypes` reapplies explicitly saved fields
after legacy XML; shared native/Cairo viewer styles honor edited display radii
without changing covalent bond thresholds. `incar_generator.load_presets` uses
the same effective resource reader. Restart applies cached defaults.
Focused checks: `test/testPersonalData.py`, `test/testPersonalDataGtk.py`,
`test/testElementData.py`, `test/testResourceData.py`, `test/testResourceHubGtk.py`.

### Shared scientific worker environment (2026-11-22)

`install/install-science.sh` installs ASE/RDKit/pymatgen into `.venv-science`,
independently of GTK. Bulk, Surface, SMILES and vibration dependency hints copy
this same installer command; their widget layout is unchanged. The former
per-library installers (`install-ase.sh`, `install-pymatgen.sh`,
`install-rdkit.sh`) were removed on 2026-12-05; `install-science.sh` is the
only science installer. `model_worker.scientific_python` centralizes
source interpreter selection while retaining legacy variables/environments;
packaged Windows worker selection remains unchanged. Projected DOS analysis
controls are described in the next section. See `doc/dependencies/README.md` for precedence
and baseline recording.

### Optional d-band analysis (2026-11-22)

Toolbar/menu → ElectronicApplet → existing graphwindowapplet.glade/GTK3 adapter
remains the plot route. The Python-created `DosAnalysis` panel is always visible
on the right as described below. Bounded scrolling keeps controls accessible
without editing shared Graph resources. Existing ElectronicControlApplet uses new
DoscarSystemPM PARTIAL_DOS(_L) arrays from the strict stdlib dos_data reader.
Analysis uses dos_analysis.py in the shared science interpreter via bounded
BulkTask; no pymatgen import in GTK. Parameter/source changes, leaving the graph
and destruction cancel stale jobs. Import failure exposes a copyable installer;
InstallHint's optional bundled flag avoids claiming pymatgen is already in the
older Windows worker. CSV includes scientific definitions and source metadata.
See doc/dos-analysis-zh.md and test/testDosAnalysis{,Gtk}.py.
testDosAnalysis, testDosCli and testDosReplay call analyze() in-process, so run
them with the science interpreter, e.g.
`PYTHONPATH=lib:src:test P4VASP_HOME="$PWD" .venv-science/bin/python test/testDosCli.py`;
under the GUI interpreter they skip (the app itself uses the science worker).

### Side-by-side DOS and analysis (2026-11-22)

ElectronicApplet reparents only its `vbox2` (existing toolbar/graph) into a
scrollable left child of a horizontal Gtk.Paned, preserving access to toolbar
buttons and labels when the pane is narrow. The right child is DosAnalysis as an always
visible Gtk.Frame, with two-column controls, wrapping property labels and a
scrollable body. Initialize the divider once at 58% plot / 42% analysis, then
leave dragging to the user. Graph menus stay above both panes; graph_box and
GraphCanvas references remain unchanged. Other GraphWindowApplet users and
shared Glade resources are unchanged. testDosAnalysisGtk checks initial widget
state and placement as well as existing calculations and export flows.

### DOS maximization / partial repaint (2026-11-22)

GraphCanvas.render now synchronizes the live DrawingArea allocation, graph page
size and Cairo backing surface before rendering. A newly recreated canvas on an
already-realized widget may receive no new size-allocate signal; it must not
keep the default 500x400 buffer or an earlier graph page size. The regression
in testGtk3 reproduces that boundary without relying on a window resize.
ElectronicApplet coalesces settled-pane redraws through one GLib idle callback;
right-panel parameter/result changes request it, and destroy cancels it. These
redraws preserve curve data and zoom bounds and do not rerun DOS analysis.
testDosAnalysisGtk covers actual maximize/restore, canvas recreation, right
options and analysis, page/surface dimensions, edge pixels and preserved zoom.

### Rounded VASP DOS energy grids (2026-11-22)

Actual local calculation checks exposed rounded printed energy columns that
fail a strict equal-step test. Only for Hilbert upper-edge calculation, grids
within HILBERT_GRID_TOLERANCE (5% of mean step) of the corresponding uniform grid
are linearly resampled. Report that choice in notes/CSV; materially irregular
grids remain unavailable. Existing moment/filling calculations keep the source
grid. testDosAnalysis adds an artificial rounded-grid case checked against a
separate NumPy/SciPy transform. No user calculation files are included in tests.

### Compact DOS controls and standalone analysis script (2026-11-22)

Keep Use last DOS line. DosAnalysis displays only atoms/orbital/spin/E−EF limits
in its completed summary; source/normalization/resampling notes remain in the
tooltip and CSV. Show the actual pymatgen distribution version in the frame
label, queried once per scientific interpreter through a short metadata-only
worker action and cached; the GUI does not import pymatgen. Energy Range (eV)
uses Emin/Emax entries with EF-relative tooltips and no range presets.

Export Python script replaces the Cancel button. Parameter/source changes and
leaving still cancel jobs. dos_metrics.py contains the shared numerical method;
dos_replay.py embeds that code and the selected summed full-grid spectrum in a
standalone script. Its representative one-site structure is an API container,
not VASP calculation input. Scripts require pymatgen but not p4vasp/source files;
optional CLI limits change the window, not the fixed atom/orbital/spin selection.
CSV excludes the embedded replay spectrum. Exports/results refuse overwriting.

### Four d-band results (2026-11-22)

Remove D_d(EF) and its definition metadata from the shared dos_metrics output.
The GUI, CSV and newly exported standalone scripts retain center, width,
window filling and Hilbert upper edge. Selection/energy limits and the other
algorithms stay the same; testDosAnalysisGtk checks four displayed rows.

### Direct spin buttons (2026-11-22)

DosAnalysis uses grouped Both/Up/Down radio buttons styled as compact buttons.
Cached TOTAL_DOS and ElectronicApplet's existing DOS-read completion update
availability without a second file read or worker. Only two-channel data enable
Up/Down; scalar/unknown data select Both and disable the separate channels.
Use-last-line respects that availability. Keep lowercase worker spin values and
source-change invalidation; the numerical backend is unchanged. GTK regression
switches both DOSCAR and XML to scalar data, calculates with Both and returns to
a polarized source, checking exclusivity, restored buttons and regular-width fit.

### Orbital combinations and headless DOS entry (2026-11-23)

Orbital uses three toggle-button rows: s/p and p components, d and its components,
f and its seven components. Each shell excludes its own components; components
and different shells combine. Clearing the last choice restores d. Spin follows
these rows. dos_selection.py supplies shared orbital/atom validation; the worker
sums each selected component once before running unchanged metrics.

p4v.py dispatches the seven positional DOS arguments (or --dos-analysis) before
GTK/native imports. dos_cli.py invokes the existing science worker and writes
exclusive CSV; single-file GUI and render flags keep their existing routes.
Export scripts creates .py/.sh together: Python embeds the selected snapshot,
Bash re-reads the source through p4v and includes an alias-free launcher fallback.
New paired files are exclusive and cleaned up on failure. No shared Glade change.

The projected analysis worker supports s/p/d/f shell totals and components in both
DOSCAR and XML. dos_selection.py provides canonical ordering and per-shell conflict
validation shared by GTK/CLI. Missing selected projections on any selected atom
are errors. Aggregated sources permit shell totals only. f columns follow VASP's
ordered real harmonics; old plotting f1..f7 map to pymatgen f_3..f3 for Use last DOS
line. Metrics use the selected summed spectrum, labels identify its shell or
selected-band for mixed shells, and standalone replay preserves the label.


### Surface source actions (2026-11-24)

SurfacePage replaces the Source combo plus separate loaders with one row of
three toggle actions: Metal preset, Use bulk result, Open POSCAR / CIF.
source_mode changes only after a successful load (or explicit preset choice);
a synchronization guard prevents GTK's programmatic toggle/click callbacks from
re-entering source actions. Cancellation/unavailable Bulk restores button state
without invalidating the previous result. Successful snapshot/file reloads invalidate
results even when the source kind stays the same. ModelsApplet/models.glade host
and toolbar wiring are unchanged; the page is built by the GTK3 adapter code.

Surface Bulk import also copies its build request into read-only Element/a/c
fields, rather than leaving stale preset defaults. Those fields do not override
the full POSCAR snapshot used for cutting. File sources clear the preset fields;
returning to Metal preset restores the user's cached preset entries.


### Periodic element editor (2026-11-25)

Settings → p4vasp data now hosts ElementTable in its own GTK window
(as of 2026-12-01). ElementTable now presents 118 colored buttons in periodic positions,
with group/period headers and detached f-block rows, rather than a TreeView.
PERIODS is shared from element_data.py with the unchanged SingleAtomPage layout.
Tile CSS uses effective catalog RGB with contrasting text; missing colors have a
neutral display fallback only. Clicking opens a compact, scrollable ElementEditor
with mass/radius/RGB/Magmom/U/J, a ColorButton and a dialog Save action. Cancel
writes nothing. Validation/conflict detection/atomic backups remain in ElementData
and ResourceStore; no new persistence format or dependency. Save refreshes tile
colors in place, preserving scroll, and restart applies cached structure defaults.
No top-level spreadsheet Save/dirty state remains. Tests exercise real dialogs,
color picker, unknowns, cancel, per-user reopen and external-write conflicts.


### Periodic table fits its panel (2026-11-25)

FittedPeriodicGrid replaces the fixed-size grid/scrolled viewport in ElementTable.
It advertises small minimum dimensions and applies a shared, bounded font size
from the current width/height before native Gtk.Grid allocation. Buttons retain
native focus, tooltips and property-dialog actions; only minimum tile padding/size
and text sizing change. Group/period positions and f-block rows remain intact.
There is no horizontal/vertical table scrollbar. testPeriodicFitGtk exercises the
actual application frame at initial size, multiple resizes, maximize and restore,
checking every tile's mapped bounds and opening Og. Other app controls retain
their own minimum window size; tiny panels trade text size for a complete table.


### Single atom shares periodic fitting (2026-11-25)

FittedPeriodicGrid now lives in gtk3/periodic_grid.py, reused by ElementTable
(default 19 columns/11 rows including headers) and SingleAtomPage (its original
18 columns/9 rows). Single atom removes its fixed tile CSS and scroll viewport,
but keeps native buttons, selection highlighting, Generate inputs and folder
workflow. Output paths use character wrapping so they cannot widen the page.
The full-frame fit test covers both tabs and selection across resize/maximize;
testSingleAtomGtk also checks small-panel tile bounds after actual input export.


### Atomic reference/settings popup (2026-11-25)

SingleAtomPage opens the nonblocking modal AtomInputDialog on element selection;
the page's Generate inputs action reopens it. gtk3/atom_input.py separates read-only
neutral references from explicit charge/ISPIN/MAGMOM/optional NUPDOWN/ZVAL/cell
settings and a synchronized INCAR-preview tab. Scrollable content keeps dialog
actions visible. Export snapshots the exact preview inputs through the existing
new-folder writer; only successful exports retain per-element session settings.
single_atom_inputs.settings_values validates spin, electron counts/parity when
ZVAL is supplied and cell dimensions; default calls still produce the original
three neutral-atom files. Charged exports without ZVAL are clearly marked
NELECT=SET_AFTER_POTCAR templates. Spin/SOC/electron tags inherited from generic
standards are removed before explicit collinear settings are applied.
atomic_reference.py reads bundled offline NIST state data (108 neutral entries);
missing assignments remain Unknown and LS labels are not orbital constraints.
No scientific dependency is imported in GTK, no global element data is edited,
and ModelsApplet/models.glade wiring stays unchanged. The reference importer,
source capture and usage guide document provenance and known limitations.

### Qualified crystal references (2026-11-25)

The existing ModelsApplet/models.glade host and toolbar remain unchanged.
AtomInputDialog adds read-only ambient phase, solid structure and conditions rows
inside its existing scrollable settings page, with a separate crystal source link.
atomic_reference.crystal_reference reads the offline crystal_states.json independently
of NIST atomic states. Unknown entries stay Unknown; phase references never drive
single_atom_inputs or spin settings. No new dependency or native renderer change.


### K-point viewer lifecycle (2026-11-25)

Analysis → View k-points remains an external GLUT window, without Glade/GTK
layout changes. A 16 ms GLib timeout pumps its events independently of the task
scheduler. Window-manager close and Escape destroy only the viewer, remove its
Dyna listener/menu/timer, and permit reopening. Two deferred GTK turns finish
freeglut's close notification/native destruction, without recursive GLUT event
processing. Use the raw destroy call and retain PyOpenGL context callback storage
until destruction finishes: the convenience wrapper releases callbacks too early
for freeglut's deferred close. The previous hide-window workaround is removed.


### Embedded startup structure preview (2026-11-25)

p4v.init now activates StructurePreviewApplet instead of InfoApplet; Edit → Info
is retained. The new embedded-only applet builds a ModeView programmatically
inside the existing frame.glade applet_box. No Glade/adapter/toolbar labels change.
It uses a display copy of INITIAL_STRUCTURE, converts POSCAR scalar/volume/axis
scales, and shares the vibration renderer's colors/radii/bonds/cell/navigation.
No ASE or extra native context is required. Invalid/empty/oversized structures
produce a placeholder; source coordinates and files stay unchanged.

Frame.showApplet switches the startup preview to the existing native-window
Control applet when Show is activated; Control directly replaces it normally.
The panel-is-present guard avoids recursion while Control initializes its native
Show applet. Show over another panel preserves existing behavior. The existing
Info menu, native editing, selections and trajectory controls remain available.

Run test/testStartupPreviewGtk.py with the documented GTK environment: actual CLI
POSCAR startup, positive/negative-volume/three-axis scales, source immutability,
Show/Control toolbar handoff including a fresh native window, explicit Info and
empty/system refresh. Linux/WSL checked; Windows/macOS not checked in this update.


### Editable embedded initial structure (2026-11-26)

StructurePreviewApplet now uses StructureView, a ModeView subclass confined to
the startup canvas. ModeView exposes its existing projection math for drawing and
picking; vibration previews retain their display-only selection behavior.
StructureView handles GTK focus/pointer Space picking, native-style toggle box
selection, Escape, Delete and arrows/Shift-arrows. Cancel incomplete boxes on
focus loss or size mismatch. Draw selection outlines and synchronize with the
shared Selection singleton/listeners, including the top Selection entry.

Edits call the same atom_movement delete/move/rotation helpers as native Show,
modify the current INITIAL_STRUCTURE and refresh applets for that system.
Preserve the camera on same-source refresh, clear selection on source changes,
and retain the existing File/Save callback (no separate preview export copy).
The frame/Glade/adapter/Show-Control transition remains unchanged. No new
scientific/runtime dependencies. testStartupPreviewGtk.py additionally calls
exercise in testEmbeddedStructureEditing.py: actual GTK events and File menu,
chooser OK, POSCAR re-read, coordinate/constraint checks and deletion to empty.


### Structure save and undo shortcuts (2026-11-29)

The main GTK window and standalone Cairo structure window register Ctrl+S
with the existing File → Save system as chooser. Ctrl+Z and Ctrl+Shift+Z
use a five-edit history attached to each system’s INITIAL_STRUCTURE.
Startup/Show, Build, Move, Rotate, Lattice, Multiply Cell and sub-Z-matrix
edits record committed snapshots.
Restoring a snapshot refreshes the structure views and Build table.
Focused editable GTK fields use local text history. Build’s raw POSCAR text
commits on focus loss, switching to the table, or saving. The embedded startup
and Measure/Build GTK integration tests exercise the chooser and both histories.

### Build atom row drag and drop (2026-11-29)

BuilderApplet registers GTK drag and drop on its atom TreeView. The
insertion indicator and edge scrolling use the displayed GTK model.
Build applies the move to INITIAL_STRUCTURE and remaps the selection
before notifying the shared structure views. Structure.reorderAtoms
keeps coordinates and selective dynamics aligned and rebuilds contiguous
species records for POSCAR output. One drop is one structure history entry.
Run test/testMeasureGtk.py for the GTK drop and POSCAR roundtrip regression.

### Adsorption Models workspace (2026-11-29)

The lazy Models notebook adds Adsorption after Surface; element data now lives in Settings.
The Glade host remains unchanged. The editable species, substrate, and result
canvases reuse StructureView with independent selections and undo histories.
They omit the Show toolbar. The fourth quadrant contains placement controls. POSCAR scaling uses
the same geometry conversion for rendering and placement. Placement translates
the selected anchor centroid to the chosen site centroid plus a normal offset
toward +c. The site label follows the number of distinct valid substrate indices.
One defines top, two bridge, three threefold hollow, and four fourfold hollow.
Placement retains the substrate cell and input selective dynamics flags.
Dual binding captures A1 and B1 individually and A2 and B2 as site selections.
Each successful capture clears that preview’s selection. The rigid placement
aligns the ordered pair vectors and offsets their midpoints along the normal.
A spacing mismatch is shown as the displacement per anchor.
Run test/testAdsorption.py and test/testAdsorptionGtk.py for geometry and GTK checks.

### Cairo Show with compatible Control (2026-11-26)

StructureWindowApplet creates gtk3.structure_window.CairoStructureWindow for
ordinary Show. It adapts the existing Control/sequence interface, reusing
StructureView/ModeView and the startup editor's controller hooks. Preserve
selection, initial-only scientific edits, current-system File Save, per-frame
camera state, constraints and an independent display copy. Window close destroys
the GTK canvas; focus restoration must not replace an embedded editor.

The adapter implements Control navigation, replication (1–10 per axis within
12000 display atoms), radii/bonds, hidden atoms, cell/background, projected arrows,
TGA/PNG screenshots and native-camera-compatible export snapshots. Native
structure normalization retains original Direct/Cartesian convention and handles
empty input. periodic_preview.geometry gains opt-in centered images/unwrapped
positions for native-compatible Show replication/export; vibration defaults stay
unchanged. Camera translation includes zoom and pan, matching render_cli.

Volume/perspective switches to a lazily created native StructureWindow and hands
its complete existing interface to Control. None/orthographic returns to Cairo;
ordinary Show never creates that native render window. This is not a Cairo
isosurface implementation or removal of native dependencies. Other FLTK model
previews/STM and GLUT remain separate. Existing info/menu/Glade/toolbar resources
and file-save routes are retained.

Checks: testCairoShowGtk.py covers shared appearance data, Control, hidden/cell/
radius/arrows, snapshot/replica/camera equivalence, initial editing/final-frame
protection, synthetic CHGCAR/perspective return and GTK close/reopen.
testXdatcarGtk.py checks Control first/middle/last and timed playback with Cairo;
testStartupPreviewGtk.py covers embedded edits and File Save; existing vibration,
navigation/geometry/GTK/applet/base regressions cover shared components.
Linux/WSL verified; macOS/Windows and frozen packaging unverified for this update.


### Bulk preview cell outline (2026-11-27)

ModelsApplet/models.glade still hosts the programmatic BulkPage. Bulk preview
now explicitly requests show_cell=True from the shared model helper, then fits
including the cell and redraws. Keep the helper's gas default unchanged; no
scientific structure, Glade, adapter, toolbar or Cairo Show change.
Actual Linux/WSL Bulk render/cell screenshot and focused build/save/cancel checks
pass. The full Bulk GTK test still fails its pre-existing 480×320 compact-window
assertion, also reproduced with HEAD's unchanged implementation/test; this update
does not claim to fix that separate layout issue. Windows/macOS not checked and
the existing Windows release has not been rebuilt for this patch.


### PNG graph export (2026-11-27)

GraphCanvas.Export appends PNG at index 7, preserving existing format indices;
.png/.PNG selects it through the shared export dialog. GraphWindowApplet and
standalone GraphCanvas use the same Export class and existing graphwindow.glade
resource/GTK3 adapter; no Glade or menu wiring changes are needed.
Render a cloned World with BasicCanvas's existing Cairo/Pango backend, add room
past the nominal bottom/right page edges for axis labels, and write PNG through
a Python binary stream for Unicode paths. Disconnect temporary canvas handlers
on completion. No new dependency or changed DOS data.
Actual synthetic DOS dialog Export checks all eight formats plus uppercase PNG,
decodes PNG and verifies dimensions/content, and independently reads SVG/AGR,
DATA and PDF. Seven vector serialization tests pass. Dialog/PNG screenshots
inspected on Linux/WSL; Windows/macOS and frozen packaging not checked here.

### Bulk replay export (2026-11-28)

The Bulk page's existing Save POSCAR dialog writes POSCAR and both replay
scripts to one new output folder. `bulk_geometry.py` supplies the same ASE
construction to the worker and the exported standalone Python script.
The Bash script calls `p4v bulk`, which dispatches to the ASE worker before GTK
or viewer imports and writes a single new POSCAR. The Windows spec includes
the source used to produce the standalone script.

### Selective dynamics markers (2026-11-28)

Surface Preview 3D uses a read-only Cairo view fitted to the full slab cell.
It shares structure display data and atom drawing with the startup preview
and ordinary Show. Atoms with at least one fixed coordinate carry an X
drawn with the sphere in depth order. Fully relaxed atoms have no mark.
The existing selection rings in editable views still indicate selection.
The marker follows the stored selective dynamics flags, with no change to
those flags or to Surface save/replay. The specialized OpenGL views retain
their existing rendering.

In the shared Cairo renderer, bonds now draw at 70% of their former width at
every zoom level, including the minimum stroke. This applies to the startup
view, ordinary Show, Surface preview, and vibration preview.

The shared startup/Show footer groups selected zero-based structure atom
indices by element, with ascending indices and periodic image duplicates
collapsed to the original atom. Overall element counts remain visible.

### Embedded Structure Measure (2026-11-29)

`Structure → Measure` uses the GTK3 adapter for the horizontal pane in
`measure.glade`. The left pane hosts the same Cairo model widget and toolbar used by Show,
Control and Build. Measure allows selection and camera controls. Its frame
chooser updates the shared model, and the right-hand tables use the displayed
physical positions and cell. Measurement rows show zero-based atom indices and
periodic offsets. Back to model restores full-width Show with the current frame,
camera and selection.

### Toolbar model workspace (2026-11-29)

The toolbar's Show, Control and Build actions share a main-window
`CairoStructureWindow` canvas. Show fills the content area. Measure temporarily reuses the same canvas in its
split pane. Control and Build reuse the
`swincontrol.glade` and `builder.glade` panels respectively on the right of a
draggable divider. Build displays and edits the initial structure while retaining the camera. Its table
shares selection with the model and keeps the selection during table refresh.
`Structure → Window` remains the explicit separate model window. The specialized
OpenGL volume controls still use their dedicated renderer.

Build tables and species selectors, Measure, the main Selection field, and
desktop DOS controls show and accept zero-based atom indices. The DOS panel
translates at the existing worker and saved-line boundaries so stored
projections, CLI calls and analysis exports keep their original meaning.

The hosted model reuses the view actions from `swincontrol.glade` above the
canvas. Front and Bottom are the remaining fixed-view presets. The toolbar uses one row when all buttons fit and greedily wraps into two, three or more rows as
the model pane narrows. Overflow arrows are disabled; all controls remain directly visible. Each axis rotation pair stays together. Show,
Control, and Build use the same view buttons. Control keeps panel-specific
pin, docking, and animation actions on the right. Perspective and orthographic projection share the structure canvas and camera.
PNG recipes retain the in-window focal distance and pan.
The background tool opens a GTK color swatch grid, initially white, with
contrasting cell edges applied when the user confirms.
The bond toggle defaults to visible and applies to the shared Cairo view and
its dedicated OpenGL handoff. An embedded viewer carries its state into Show.
The shared Sphere slider covers 1×–3× and maps to the same radius factor as
Control. The toolbar readout tracks the actual value, including values chosen
with the wider Control slider. Since 2026-12-08 the toolbar shows only a compact
"●" button: click opens the slider in a popover, scrolling over it steps by
0.1× and shows the size on the button for about a second, and the tooltip
gives the current size. Axis rotation buttons read "− X +" (−15° / +15°).
The buttons on either side of X, Y and Z step the Cairo camera by +15° on the
left and −15° on the right around the corresponding world axis through the
mass-weighted center of the displayed structure and its replicas.
They compensate camera pan to preserve that point on screen and are disabled
while the dedicated OpenGL renderer is active.

The startup viewer and the separate `Structure → Window` viewer also show these
tools. A startup action that requires Show's full window interface opens the
main-window model with its camera and selection carried over. Measure shows
camera, zoom, cell visibility and background tools beside its read-only model.
The main application toolbar loads its Open icon by theme name and uses
bundled icons for INCAR, Vibrations, and Models. It avoids the legacy GTK
stock-icon pixbuf fallback.

### Embedded STM workspace (2026-11-29)

The STM toolbar opens a GTK split with the sampled STM surface and camera
controls on the left and the existing `stmcontrol.glade` settings on the right.
The Cairo canvas projects the native height or constant-current plane and
uses bounded tessellation for interactive display. The native routines still
read PARCHG and calculate planes, statistics, and smoothing. The
standalone OpenGL `STM Window` applet is kept for old sessions but has no menu
entry since 2026-12-11.
The incremental charge reader uses the SWIG process's explicit `next()`
method and releases its file and charge lock when it finishes.

### Shared model lifetime across toolbar switches (2026-11-30)

Build and Control borrow the hosted Cairo model widget. The frame detaches the
widget before removing their split pane so GTK can reuse it when the user
returns from INCAR or another panel. `test/testModelToolbarSwitchGtk.py`
exercises the actual toolbar signals after CONTCAR startup and checks that
the shared model and Build atom table remain visible after repeated switches.

### Drag selected atoms (2026-11-30)

Editable Cairo structure canvases use Ctrl + left drag to translate the selected
atoms in the screen plane. The view previews the displacement while dragging
and commits it on release as one undoable edit. Escape or loss of the pointer
grab cancels the preview. Ctrl + left drag still spins with an empty selection.
The existing Cartesian displacement conversion preserves the structure's
coordinate representation and selective-dynamics flags.

### Drop files and folders on the main window (2026-12-07)

`gtk3/file_drop.enable_file_drop` registers the main window as a
`text/uri-list` (and plain-text path) drop target, the GTK 3 form of Finder,
Explorer and Linux file-manager drops. Child widgets with their own targets
(Builder rows, entries) keep them. `Frame.openDroppedPaths` loads after the drop
returns to the main loop. `dropped_paths.resolve` is GTK-free: a file opens as
with File › Open; a calculation folder opens like `p4v` started in it
(vasprun.xml, else DOSCAR with POSCAR/CONTCAR structure, else POSCAR folder,
CONTCAR, XDATCAR); a folder of calculations (NEB `00…NN`) opens each direct
subfolder and loose structure files (at most 64 subfolders). Open items are
activated rather than duplicated; unreadable items report an error.
Checks: `test/testDroppedPaths.py`, `test/testFileDrop.py` (never-shown
window), `test/testFileDropFrameGtk.py` (shows the main window).

### Structure sphere default 2.0× (2026-12-07)

The startup preview, Show window, its toolbar Sphere slider and the Control
sphere adjustment start at 2.0× (radius factor 1.0) from
`viewer_style.STRUCTURE_SPHERE_SIZE`. Vibrations and Surface previews
(`ModeView`) and the native Models preview window keep their own size.
Checks: `test/testCairoShowGtk.py`, `test/testMeasureGtk.py` (show windows).

### Models › NEB (2026-12-07)

`gtk3/neb.py` adds a sixth Models tab, created lazily. `NebPage` is a
`Gtk.Paned`: settings on the left; `NebViewer` on the right, a read-only
`StructureView` with a private selection, unwrapped positions, kept camera,
XDATCAR-style first/back/play/forward/last at 200 ms, a slider and Loop.
`ase_neb.py` validates end states (atom count, species order, cell within
0.001 Å), interpolates in the ASE worker (`NEB.interpolate(mic=True)`, then
IDPP with ASE's `IDPP`/`MDMin`, 0.1 eV/Å, 100 steps, reporting convergence),
flags short contacts, and writes `00…NN/POSCAR` with end states verbatim.
Saving optionally adds INCAR (end-state INCAR plus the NEB preset task, now
VTST tags in `data/incar/presets.json`) and POTCAR
(`potcar.prepare_for_poscar_text`, exact bytes). The frozen Windows worker gains
`--neb` and the `ase.mep`/`ase.optimize.mdmin` hidden imports (not built yet).
User guide: `doc/neb-zh.md`. Checks: `test/testAseNeb.py` (science
interpreter), `test/testNebPage.py` (never-shown window),
`test/testModelsLazyGtk.py`, `test/gtk3_applet_smoke.py
p4vasp.applet.ModelsApplet.ModelsApplet`, `test/testPotcar.py`.

### Settings › General (2026-12-07)

`Settings → p4vasp data` (`ElementSettings`) is now a notebook: **General**
(`gtk3/general_settings.py`) and **Elements** (the existing `ElementTable`).
General edits the POTCAR `library` field of the personal `potcar` resource
(empty = auto-detect under `database/`; a folder without element/POTCAR files
is refused) and `sphere_size` in the new personal `general` resource
(`data/resources/general.json`, 0.5–5, default 2.0; overrides in
`~/.p4vasp/resources/general.json`). `general_settings.sphere_size()` feeds
`viewer_style.structure_sphere_size()`, read when structure views open.
Checks: `test/testGeneralSettings.py` (temporary store, synthetic library,
never-shown window), `test/testPeriodicFitGtk.py` (shows the window),
`test/testResourceData.py`, `test/testPersonalData.py`.

## Analysis menu (2026-12-11)

The Electronic, Convergence and Mechanics menus are merged into one grouped
Analysis menu. Applets keep `menupath=['Analysis', label]`; `p4v.py`
`ANALYSIS_ORDER` sets the order and separators (unknown Analysis applets go
last). `STMWindowApplet.menupath` is None. `Graph.fitBottomMargin` raises
`view_ymin` on short plots so the x tick labels and title fit; the template
value returns when the page is tall enough. `test/testConvergenceGtk.py`
covers the menu, the plots and the margin.

## Analysis page (2026-12-11)

The sidebar buttons DOS+bands, Vibrations and STM are replaced by one
Analysis button (`AnalysisApplet`, `data/glade2/analysis.glade`,
`lib/p4vasp/gtk3/analysis_hub.py`). `analysis_hub.GROUPS` is the single list of
groups, labels, descriptions and the files each tool reads; `p4v.py`
`ANALYSIS_ORDER` comes from `menu_order()`. A card opens its tool by
activating the Analysis menu item of the same label. File hints only check
that a file exists in the calculation folder; cards stay clickable.

## Accent color (2026-12-11)

Settings › General › Appearance › Accent color stores `accent` in general.json
(`general_settings.ACCENTS`: blue, pink, purple, green, orange, teal; validated
in `resource_data`). `gtk3/theme.ACCENT_COLORS` overrides the CSS accent,
selection, sidebar and chrome colors per light/dark; `viewer_theme.themed()`
gives the 3D views the accent and a faint background tint (cached dict per
mode and accent); `icons.colors()` takes the accent from the palette. Blue is
the original look. Sidebar app tiles keep their own colors.

## Interface language (2026-12-14, 1.1.0)

Settings › General › Language stores `language` (one of the codes in
`i18n.LANGUAGES`: `en zh_CN zh_TW es hi ar fr pt ru ja de`) in
general.json (validated in `resource_data`); `P4VASP_LANGUAGE` overrides it.
`lib/p4vasp/i18n.py` reads it once at start; when it is not English,
`install_gtk3()` (called at the end of `p4vasp.gtk3`) wraps the GTK3 text
setters and constructors (labels, buttons, menu items, frames, expanders,
window/dialog titles, tooltips, dialog buttons, ComboBoxText items, message
dialogs, tree columns, notebook tabs, entry placeholders) so the English text
in Python and Glade is looked up in `data/i18n/<code>.json`. `zh_CN.json` holds
every key; `zh_TW.json` is generated from it with OpenCC `s2twp` (then 函式→函數,
影象→影像, 常規→一般, “”→「」); the other catalogs use the same keys. Arabic sets
the GTK default direction to right-to-left. Add a new string to `zh_CN.json`
first, then to the other catalogs (missing keys fall back to English). Entries and text
views are never translated. A catalog key with `%s`/`%d`/`%g`/`%.Nf`, or ending
in `: ` or ` — `, also matches the filled-in text; a captured value that is
itself a catalog entry is translated too (`Open %s`).

Code that reads text back must use the English value: menu items keep their
English widget name (`getMenuItem` compares names, `p4v.py` sets the name from
`i18n.source(label)`), `ComboBoxText.get_active_text()` returns the English
text that was appended, and text drawn with Pango (`gtk3/welcome.py`) calls
`i18n.tr` itself. Tests that assert English labels must run with
`P4VASP_LANGUAGE=en` (the default). To find untranslated text, run the GTK tests
with `P4VASP_LANGUAGE=zh_CN P4VASP_I18N_MISSING=/path/missing.txt`. Hindi and
Arabic need a system font with Devanagari/Arabic glyphs (most desktops have
one; the bundled Noto Sans SC covers Chinese and Japanese kana). Native
FLTK/OpenGL windows and plot axis labels stay English. Check: `test/testI18n.py`.

### V2 (GTK4, `gtk4` branch)

V2 uses the same `i18n.py`, catalogs and `language` setting (also in V2
Settings › General), but does not wrap GTK setters: the source text is English
and every displayed string is an explicit `tr('English')`, in `lib/p4vasp/gtk4/`
and in the non-GTK modules V2 shows (`geometry_tools`, `structure_ops`,
`plot_model`, `electronic_data`, `phonon_data`, `vac_data`, `kpoints_mesh`,
`mlip_task`, `mode_render`, …). `i18n.prepare_gtk4` sets the font and the
right-to-left direction. Text made only of placeholders and punctuation is never
a catalog key: use `punct('%s: %s')` (full-width in Chinese, Arabic comma and
semicolon in Arabic), `enumeration()` to join lists (、 in Chinese and Japanese)
and `sentence(text)` for a full stop (。 in Chinese and Japanese). When the English
of a new V2 string already is a catalog key with a different meaning, choose
other English rather than change the 1.x translation. The Ctrl+K search keywords
stay as written (English plus Chinese words), so Chinese words find functions in
any language. V2 tests run in Chinese by default (`test/gtk4_harness.py`), which
checks the zh_CN catalog; `test/testV2Language.py` walks every widget of the
English window (no Chinese left, apart from community names and the daily
quote) and of the Arabic window (right to left).

Running V2 (2026-12-14, the GTK3 interface is no longer on this branch):
`PYTHONPATH=lib python3 p4v.py [files or folders]`, or `bin/p4v.sh`;
`p4v.py --check` opens the window, prints the GTK / libadwaita versions and
quits. Tests without disturbing the desktop, from `test/`: under Xvfb
(`Xvfb :91 &`, then `DISPLAY=:91 python3 testV2Shell.py`; OpenGL view) and
under Broadway (`gtk4-broadwayd :7 &`, then
`GDK_BACKEND=broadway BROADWAY_DISPLAY=:7 python3 testV2Shell.py`; Cairo
fallback). Run every `testV2*.py` this way (`testV2Language.py en`), plus the
non-GUI tests and `testI18n.py`.
