# Q-Robot Project Memory

## Shared POTCAR choices - 2026-12-25

- Updated actions/inputs/pp.py, bin launchers, catalog/registry, web library
  and viewer POTCAR resources/settings. CLI and Inputs Prep share per-library
  defaults under ~/.q-robot. Existing QROB_POTCAR_DIR remains usable.
- Added install/install_cluster.sh, install/cluster_potcars.py, desktop pp.py
  link, archive ignore rule, tests/test_pp.py and setup, usage and handoff docs.
  Only user-supplied local archives are supported. No licensed data included.
- 67 tests passed across test_pp, test_cli, test_web and test_installer.
  17 desktop POTCAR/resource tests passed under Python 3.9 -S. Rechecked
  all five pp cases after tightening argument parsing. Synthetic data only.
- Next on each target machine run `qr --read-only pp --list Cu`.
  No live cluster, real PAW library or interactive desktop validation here.

## Wulff Construction - 2026-12-23

- Added brain/wulff.py, viewer/data/wulff.json, actions/structure/wulff.py,
  desktop gtk4/wulff_page.py and model_panel.py integration. Updated
  bin/q-robot, registry, web catalog, README, handoff and docs/wulff.md.
- Verified 154 Tran DFT energies against surfaces.json and its alternate
  units. Cu and Mo use 12 families, ten other metals use 13. The ASE
  high-index BCC layer probe failed, so the ASE factories use analytic
  cubic interlayer distances. tests/test_wulff.py compares all 12 cuts
  with independent bulk-site enumeration at 300 atoms.
- Initial CLI/web/Wulff tests passed (78). After expanding presets all 20
  Wulff tests passed. Tested actual GTK worker with a mock window and
  temporary folder writes for Pt279, Cu321 and 2 nm Fe339. No live DFT
  or packed Windows verification. Next validate a selected geometry
  against relaxed catalyst structures. See docs/wulff.md for limitations.

## Local calculation summaries and web comparison - 2026-12-22

- Added brain/summary.py and actions/analysis/summary.py, registered qr summary
  in actions/registry.py and bin/q-robot, rebuilt web/library.js. Updated
  README, actions docs, docs/{agents,migration,web}.md and HANDOFF.md.
- Added web/batch.js and updated web/{index.html,style.css,viewer.js}
  for summary comparison, force arrows and undoable selective dynamics.
- 70 tests passed across tests/test_{summary,cli,web,job_inspection}.py.
  Synthetic partial output caught a premature NSW diagnostic. Limit hints
  now require a finish marker. Isolated headless Chrome passed
  tests/web_navigation.js including sorting, filtering, row opening,
  force invalidation and constraint export/undo.
- No live VASP or scheduler validation. Spectra are header metadata.
  Next compare qr summary runs --children --json against reviewed
  archived calculations. Desktop comparison and charge overlays remain open.

## Claude requests and sign-in - 2026-12-22

- User reported 32 strict tools rejected with HTTP 400. Local desktop
  catalog had 31. Capped strict schemas at 20 in viewer/lib/p4vasp/ai/providers.py,
  prioritizing writes and retaining all definitions. Updated viewer/test/testAIAssistant.py.
- Clarified separate ant CLI setup in viewer/install/install-ai.sh and
  viewer/lib/p4vasp/gtk4/settings_dialog.py. No ant on this PATH.
- All 18 assistant tests passed with a temporary SDK and mock endpoints,
  including 19/20/21/32 tool catalogs. No live API call, sign-in or
  credential change. Next restart Q-Robot and retry the question.

## Web mouse editing and history - 2026-12-22

- Updated web/index.html, style.css, viewer.js, navigation.js and docs/web.md.
  Box select replaces selection, Shift-drag adds through all layers. Drag
  selected atoms in the screen plane. Esc cancels. Undo and Redo share 30
  selection and geometry steps per file and leave the camera unchanged.
- All 11 tests/test_web.py checks passed. Extended tests/web_navigation.js
  and ran in isolated headless Chrome with simulated mouse and key events.
  Verified single and group drags after orbit and zoom, box and additive
  selection, cancellation, undo, redo, keyboard focus and redo invalidation.
  Node syntax and git diff checks passed. Next try qr web with a physical
  mouse in Safari. Touch dragging remains outside this mouse update.

## Web structure editing - 2026-12-22

- Updated web/index.html, style.css, viewer.js and structure.js for toggle
  selection, Cartesian moves, axis rotations, undo and geometry downloads.
  See docs/web.md for controls and export limits.
- All 11 tests in tests/test_web.py passed including a skew POSCAR round trip
  checked with ASE. Ran tests/web_navigation.js in temporary headless Chrome
  with simulated canvas clicks on the default slab and XYZ, edits, undo and
  inspection of the download blob. No native save dialog or Safari test.
- Next check with `qr web` in Safari and reopen a saved structure.

## One-command installation - 2026-12-22

- Added install/install.sh, ignored /.qrobot/, updated README.md,
  install/INSTALL.md, docs/visualization.md and HANDOFF.md. Added
  tests/test_installer.py and the install-ubuntu job in .github/workflows/tests.yml.
- Tested a temporary checkout with spaces on Apple Silicon using existing
  Homebrew system packages, --skip-deps and a Python 3.12 override. Verified
  native import, science probes, both launchers outside the checkout, two
  repeat builds and one PATH entry in a temporary Zsh configuration. Isolated
  SWIG writes after observing a tracked cODP.py change in the first trial.
- Four installer tests passed including simulated Ubuntu and Intel Mac
  plans. No live Intel Mac or clean brew installation tested locally.
- Confirmed installer commit e91699c on GitHub main. In Actions run
  50978502949, Ubuntu 24.04 installation and pytest passed. The viewer
  check for Welcome navigation and document tabs failed again, as in
  the preceding run 50959782761. Investigate that check separately.
- Intel Mac support uses Conda for RDKit and pymatgen. Next verify on
  physical Intel hardware with Homebrew, Xcode Command Line Tools and
  Conda on PATH. Run `bash install/install.sh --dry-run`, then
  `bash install/install.sh` and check `qr` and `qr web` in a new terminal.

## Community web navigation - 2026-12-21

- Added desktop Community sidebar order, Welcome, offline catalogs, support
  contacts, settings, shortcuts, activation instructions and five locked
  previews in web/. Updated bin/q-robot, docs/{web,catalysis,migration}.md,
  README, HANDOFF and tests/{test_web.py,web_navigation.js}.
- 57 focused web and CLI tests passed. Headless Chrome checked navigation,
  search, synthetic pointer events and model retention at two widths.
  The reported cursor-following “Connecting…” popup did not reproduce.
  Safari inspection timed out. Guest launch requested successfully, visual
  confirmation pending. Next compare qr web and qr web --guest on the Mac.
  Regenerate library.js with python web/build_library.py after catalog edits.

## Integrated catalysis update for main - 2026-12-21

- User requested all Q-Robot work on main, including the earlier Community
  licensing, desktop, job tools and web changes. This supersedes the earlier
  web-only publishing scope. No deployment, release tag or live calculation.
- New brain/{dft,surface}.py, actions/analysis/dft.py, registry and launcher,
  viewer ase_import and GTK Measure, web slab/report controls and ASE CO/Pt
  example. See docs/{catalysis,dft-software,web,agents,migration}.md,
  README and HANDOFF. Updated environment, CI, usage, counts and tests.
- Local tests/ suite with temporary py4vasp-core 1.0.0 passed 181 tests.
  Synthetic HDF5 verified energy history, force and geometry. Other quantities
  depend on the source file and reader. Checked 24 rotated skew cells against
  explicit image enumeration and ASE with the nonperiodic vector removed.
  GTK testV2Tools passed, with existing cmatrix finalizer warnings on exit.
  Chrome exercised pair selection, view buttons and imported JSON.
- Next check representative real HDF5 outputs with `qr dft vaspout.h5 --quantity energy`.
  Scientific environment required. No external solvers or live scheduler tested.

## Browser structure viewer - 2026-12-21

- Added `qr web` and `qr web --path` in bin/q-robot, static web/ assets with
  bundled 3Dmol.js 3.0.0 and license, ASE-generated examples, tests/test_web.py,
  docs/web.md and updates to README.md, docs/migration.md and HANDOFF.md.
- Local Chrome rendered C60 and silicon. A temporary test page exercised styles,
  cell toggles, the atom callback and PNG decoding. Web and CLI tests passed
  (55), including ASE comparisons of skewed Direct and Cartesian inputs.
- Isolated codex/web-viewer branch from origin/main for GitHub publication.
  All 154 tests in tests/ passed on that branch. Unpublished desktop and
  licensing commits and the local scientific changes were excluded.
- Local Community viewer only. No hosting, paid features, remote execution or
  data uploads. First XYZ frame or element-labeled POSCAR/CONTCAR only.
  Next run `qr web` and check representative user files in Safari and Firefox.

## Job scripts and scientific helpers - 2026-12-20

- Reviewed seven existing job scripts and all 16 brain modules. See
  [the review](docs/job-brain-review.md) for decisions and limitations.
  Added read-only job_status in actions/jobs, bin/q-robot and actions/registry.py.
  Updated check_converge, job_path, ej.sh, rmall.sh and save_calculations.sh.
  Preserved autocheck.sh submission behavior and legacy checker codes.
- Updated brain/{job,outcar,data,data_analysis,doscar,eigenval,kpoints,lattice,vasprun,xdatcar}.py
  and actions/analysis/{pbeband,hseband}.py. Added ASE minimum-image geometry,
  optional pymatgen band parsing, versioned caches and explicit missing evidence.
  Updated README.md, actions/{README,USAGE}.md, docs/{agents,migration}.md and HANDOFF.md.
- Local evidence from tests/test_job_inspection.py, tests/test_brain_modernization.py,
  tests/test_cli.py and the full tests directory (165 passed). All five job shell
  scripts passed bash -n. Python compilation, diff checks, all 16 imports and
  a read-only JSON inspection in an empty temporary directory passed. Simulated
  Slurm and synthetic files only. No live scheduler, submission or resubmission.
- Next use `qr --read-only --json job_status DIR --skip-slurm` for offline evidence.
  Add mocked retry and duplicate-submission tests before automating autocheck.sh.

## Sidebar references and desktop layout - 2026-12-19

- Added GTK4 reference_pages.py and data/resources/learning.json. Shortcuts
  shares F1 bindings. Resources adapts the requested qrob data into 382
  entries with expandable categories, lesson steps and offline search.
  No sibling checkout edits or runtime dependency. Updated README,
  docs/visualization.md, HANDOFF, i18n and icons.
- GTK4 layout.py, app, window, settings, modeling, scripts, help, run and
  update views use wider preferences, shared element grids, compact headers
  and sidebar grouping. Test coverage in viewer/test/testV2References,
  Settings, MainWindow, Community, Pilot and Language.
- Mac checks passed for both editions, Chinese and English references,
  Arabic/English interface, activation, settings and update dialogs.
  Visible bounds and zero scroll range checked for all 118 elements at
  900×680 and 620×520. Parsed changed source, JSON and SVG. Existing
  Vector exit warnings remain. No Linux/Windows UI or external URL checks.
  Next run qr → Settings → Elements or Resources → ENCUT.

## AI assistant controls - 2026-12-19

- GTK4 ai_panel.py combines the switch, model and settings. The new
  data/icons/structure-copy-symbolic.svg opens summary options beside
  conversation copy and save. Updated testV2Ai.py and HANDOFF.md.
- Mac English and Chinese UI tests passed with mock clipboard and provider.
  Inspected both screenshots. 12 context/layout tests passed. Optional
  supercell case skipped without a science interpreter. Existing Vector
  exit warnings persist. No live provider contacted.
- Run qr with a structure and open AI Assistant to see the toolbar.

## Open controls and Q-Robot updates - 2026-12-19

- GTK4 community.py, window.py, welcome_art.py and i18n move Open below
  the quote. Structure has a centered empty prompt and a compact left
  folder button with a model. Mac screenshots inspected in English.
- Compared the maintenance updater locally. Adapted update_check.py and
  gtk4/update_ui.py to Q-Robot tags, daily checks and explicit fast-forward
  on main. Kept legacy package_update.py independent. Updated CHANGELOG,
  visualization guide, HANDOFF and testUpdateCheck/testV2Community/testV2Update.
- 27 tests passed, five PowerShell cases skipped. Mac Community (EN/ZH),
  MainWindow, Update and SuggestionMarks passed. Existing Vector shutdown
  warnings persist. Tested mocked GitHub and temporary Git repositories only.
  Next, run qr and open Q-Robot updates. Verify with a published tag on
  a disposable main clone before distribution. No release or push performed.

## Step 5 code entry - 2026-12-19

- GTK4 community.py enables typing and Paste before issuer setup. Activate
  accepts nonblank input and checks key availability on submission. Updated
  testV2Community.py, README, visualization guide and handoff.
- 10 focused tests and both Mac UI scenarios passed with a mock clipboard,
  missing key and temporary valid setup. Existing Vector exit warnings persist.
  Open qr → Activate to check entry without unlocking the viewer.

## Inline Professional previews - 2026-12-19

- GTK4 window, community, analysis and AI panels show disabled previews
  instead of upgrade pop-ups. The bottom Activate button opens the guide.
  Successful activation from a preview restores that panel. Updated README,
  handoff, visualization guide, GUI tests and CI screenshot paths.
- 10 focused tests passed. Mac English/Chinese GUI checks covered all five
  previews, preserved model, temporary activation, renewal and relaunch.
  Existing Vector exit warnings remain. No Windows or Linux validation.
- Try qr and select Modeling, then Activate. Use python -m licensing demo
  to exercise activation. No permanent keys or live calculations used.

## Five-step activation guide - 2026-12-19

- GTK4 community.py presents purchase, ID copy, private contact, wait and
  activation steps. pilot.py shares ID generation before and after setup.
  Paste fills the field only. Activation still requires the issuer key.
  Updated translations, docs, handoff and viewer tests.
- 10 licensing/visualization tests passed. Mac English and Chinese screenshots
  inspected. Temporary GUI tests used a mock clipboard and covered invalid
  input, activation, restart, Community ID and renewal. Existing Vector exit
  warnings persist. No live payment or permanent issuer.
- Open Activate for the guide or python -m licensing demo for the test flow.

## Direct qr action invocation - 2026-12-19

- bin/q-robot accepts qr ACTION ARGS and launcher flags before ACTION.
  Older run syntax remains valid. Updated actions/catalog.py, Scripts,
  Help, CLI and GTK tests, installation, usage, migration and agent guides.
  Use qr ./NAME for paths matching an action.
- 151 tests passed. All 80 direct help results matched the catalog. Dry-run
  plans for check_converge matched, queue test used a mock. No live cluster
  actions. Mac Scripts check passed with existing Vector exit warnings.
- Try qr check_converge --help or qr --dry-run check_converge DIR.

## Sidebar order by edition - 2026-12-19

- GTK4 window.py and community.py put all five locked rows below Activate.
  Successful activation restores normal order and removes Activate from the
  sidebar and search. Renew from Settings. Updated GUI tests and docs.
- 10 licensing and visualization tests passed. Mac GUI checks covered
  invalid and valid registration, structure preservation, relaunch, locked
  panel activation, renewal and Community navigation. Existing Vector exit
  warnings persist. Windows and Linux were not tested locally.
- Run qr or the configured test viewer to check the corresponding sidebar.

## Activate sidebar - 2026-12-19

- GTK4 community.py and window.py add Activate below Support and Ctrl+K
  access. Includes instructions, issuer contact, registration ID, local
  code verification and expiry. No issuer configuration changes. Updated
  translations, docs, handoff, GUI tests and screenshot workflow.
- 10 licensing and visualization tests passed. Mac GTK4 tests covered
  English and Chinese activation, invalid codes, renewal, Community fallback
  and preserving a structure. Existing Vector shutdown errors persist.
  Windows and Linux not exercised.
- Open qr → Activate for instructions or use the configured test launcher
  to enter a disposable code. This Mac remains test-only.

## Scripts sidebar - 2026-12-19

- GTK4 scripts_page.py and window.py expose read-only catalog usage in both
  editions. Added localized controls, navigation tests, CI screenshot,
  visualization guide and handoff. Catalog covers 80 records with extensions
  and compatibility names. No change to license timing or command execution.
- 55 focused CLI, visualization and licensing tests passed. Eight dry runs
  and macOS English/Chinese Community navigation passed, screenshots checked.
  Existing native Vector shutdown errors persist. Linux and Windows untested.
- Reopen qr and select Scripts. Action descriptions come from actions/catalog.py
  and remain in English. Offline validity relies on the local clock.

## License Manager compatibility - 2026-12-19

- Test Mac only per user. Separate local q-robot-license project contains
  the dashboard, sample-data launchers and source-only zip. No permanent
  issuer created. No GitHub push. Viewer adds a 30-day startup reminder,
  early renewal in Settings and protection against earlier expiry codes.
  Updated GTK4, client, translations, tests, licensing guide and handoff.
- Local pytest 149 passed. Three manager tests, Tk smoke test, initial
  and extended code verification and macOS GTK4 activation and renewal
  passed. No physical-device enforcement, Windows or Linux validation.
- Open the manager's test launcher, then Test Q-Robot.command. Use fake
  records only. Private issuer setup remains for the owner's computer.


## First persistent registration planning - 2026-12-19

- User reports the demo works. Inspected the issuer, client, and license
  notices. Neither default persistent directory existed on this Mac.
  Only PROJECT_MEMORY.md changed. No purchase, signing key, or release created.
- Choose a privately controlled issuer machine before running
  `python -m licensing init`. See docs/licensing.md. Review GPL distribution
  rights and package the verification key before a customer rollout.

## Annual offline pilot - 2026-12-19

- Replaced launch-time networking with annual offline registration in
  licensing/, viewer/lib/p4vasp/pilot.py, GTK4 and Chinese strings. Updated
  docs/licensing.md, README, handoff, visualization guide, tests and CI.
  Each purchase covers three installation IDs until its UTC anniversary.
- Local pytest 148 passed. Temporary CLI issue/register/list and macOS
  demo, activation and simulated expired renewals (English and Chinese)
  passed. No Windows or Linux validation. No payments, server or remote
  revocation. Local clock and installation files are trusted.
- Next try `python -m licensing demo`. For persistent use see docs/licensing.md.
  Distribution rights and production packaging remain open.

## Local licensing pilot - 2026-12-19

- User chose loopback only and a server check on each Professional launch.
  licensing/ stores hashes, assigns up to three installation tokens, and
  supports release and revocation. viewer/lib/p4vasp/pilot.py and GTK4
  app, window, community and settings implement opt-in activation. Updated
  Chinese strings, CI, README, docs, handoff and test fixtures.
- Local pytest 148 passed including concurrent allocation. macOS demo startup,
  English and Chinese testV2Pilot and testV2Community passed. Existing Vector
  teardown errors after Community test. No Windows, Linux, hosted service
  or cluster tests. No production secrets. Existing sessions remain open.
- Next run `python -m licensing demo` or follow docs/licensing.md for repeated
  launches. Pilot only, no public deployment or commercial access enforcement.

## Community desktop preview - 2026-12-19

- bin/q-robot and viewer/lib/p4vasp/qrobot_version.py report v1.0.0.
  GTK4 app, window, community, settings and Chinese strings expose Structure
  and five Professional previews. README, visualization guide and handoff updated.
- Local pytest passed 146 tests. On macOS testV2Community.py checked a temporary
  Cu structure, sidebar, search, shortcuts, Support and Settings in Chinese and
  English. Screenshots inspected. Native Vector cleanup printed ignored errors
  at interpreter shutdown. No Windows or live cluster validation.
- CI includes the new preview test. Previous panel fixtures use legacy mode.
  This UI collects no keys. Existing source and CLI remain accessible. Next
  decide on licensing rights and an activation service before selling access.
  Run `qr --version` and `qr` to inspect the preview.

## Connected viewer workflow - 2026-12-19

- Structure and Modeling open the active frame in Inputs Prep. → Models.
  The last successful folder feeds Run unless the user chooses another
  source. Global Settings owns the POTCAR library. Run offers VASP, UMA,
  MACE, molecular UFF and EMT. See docs/visualization.md and HANDOFF.md.
- Added brain/neb.py and GTK4 NEB results using the final sigma→0 energies.
  Support uses four original images under viewer/data/support only. Verified
  the four rendered codes against the originals offline, without joining.
- Local tests passed (146 root, 8 viewer launcher tests). GTK workflow
  50530899469 passed. Synthetic NEB and POTCAR data, real RDKit/ASE water
  relaxation and EMT tests. No live VASP, UMA, MACE or scheduler runs.
- License review covered the root MIT and inherited viewer GPL notices.
  Licensing remains unchanged. Next manual check is qr with a local model.

## Deferred idea — remote cluster submission (2026-12-18)

The user explicitly deferred this idea. Leave Run local-only until the user
asks to revisit it. No implementation or cluster access is scheduled.

- A future Cluster option could map mounted folders to remote paths, use
  rsync for local-only files, and submit a user-selected script such as
  `run_vasp_single` via SSH and Slurm. Preview the destination and command,
  confirm submission, record the job ID and guard against duplicate retries.
- Keep host profiles, paths, scripts and job history outside the public
  checkout. Use existing SSH authentication and fictional examples in Git.
- If reopened, start with mock jobs and share the same logic across the GUI,
  CLI and AI tools. Monitoring and result retrieval could follow.

## Grouped actions and Run sidebar - 2026-12-18

- Removed actions_py/ and actions_bash/ after resolving all 87 links to
  actions/. Updated tests, actions/jobs/autocheck.sh, skills and guides.
  Kept extensions/. Before and after JSON inventories matched byte for byte
  (72 default, 80 total). Local pytest passed 142 tests and bash -n passed.
- The GTK4 Run panel follows Input files. See docs/visualization.md for
  local VASP, MPI and saved-file checks. Linux run 50426484222 passed
  the viewer checks. Inspected its Run screenshot. Process tests used mocks.
  No real VASP launch, Slurm job or live scheduler validation.
- Next check for users migrating external scripts is qr show NAME for the
  grouped path. Configure local executable paths separately per machine.

## Q-Robot help and identity - 2026-12-18

- Viewer GTK4 Tutorials and F1 now use qr and Q-Robot guides. Community,
  Resources, About, settings, AI messages and exports use the project identity.
  Replaced the inherited background update check with manual Q-Robot guidance.
  Kept original credits, Python imports, settings and chat paths.
- Local pytest passed 142 tests. AI tests passed 15 with 2 optional skips.
  Linux GTK run 50392181775 passed. Verified the Chinese tutorial preview
  and rendered an 800x800 PNG locally from a sample XYZ file.
  Next manual check on macOS is to reopen qr and select Tutorial or press F1.

## Welcome sidebar and QR removal - 2026-12-18

- Welcome is the first navigation row in viewer/lib/p4vasp/gtk4/window.py.
  The tab strip belongs to the document column. Community contacts are
  text only. Removed the image files, QR handlers and package references.
- 142 local tests passed. Xvfb main-window tests and screenshots confirmed
  sidebar placement, document retention, the QR-free start screen and copy
  buttons. No visible Mac window opened. Check GitHub Tests for translations
  and the final Linux run. Windows packaging was not built.
## Grouped action consolidation - 2026-12-18

- All 70 Python and 10 Bash entry points now live in six functional
  folders under actions/. See actions/README.md and actions/registry.py.
  actions_py/, actions_bash/ and extensions/ retain relative links only.
  The launcher and shell setup now use the functional directories.
- All 142 local tests passed. Compared all 80 catalog entries with the
  earlier checkout. Only eight paths changed. Verified script syntax and
  dry runs without legacy directories and a synthetic Cu structure round
  trip. Both shells resolved the new paths. Live Slurm jobs and the Linux
  Bader binary were not run. See GitHub Tests for Linux verification.
## qr launcher - 2026-12-18

- bin/qr links to q-robot. Both accept the same commands. Updated docs,
  translated desktop hints and the virtual display startup check.
- Eight focused tests passed. Interactive Zsh resolved qr and exported
  the same water XYZ PNG byte for byte. See GitHub Tests for GTK startup.
## Short viewer commands - 2026-12-18

- bin/q-robot opens GTK with no arguments or with paths. Adding -o or
  --output exports PNG. Explicit view, render, run, list and show remain.
- Seven focused tests passed. Interactive Zsh produced an identical PNG
  with the shorter syntax. Check GitHub Tests for no-argument Xvfb startup.
## Multi-format viewer and robot icon - 2026-12-18

- New robot mark in viewer/data/icons (SVG and matching PNG), used on the
  welcome page, in About and as the GTK window icon. See docs/visualization.md
  for QROBOT_SCIENCE_PYTHON and supported extensions. Both entry points use
  viewer/lib/p4vasp/ase_import.py. Additional imports are geometry only.
- Local synthetic desktop loader and PNG checks covered XYZ, CIF, GEN, GRO,
  CELL, RES, CSSR and MCIF. Six launcher and five ASE tests passed. Check
  GitHub Tests for the virtual desktop and icon assertions.
## Desktop branding - 2026-12-18

- Q-Robot now identifies its GTK4 window, application, welcome page and
  About dialog through viewer/lib/p4vasp/branding.py. Preserve upstream
  credits, licenses, Python module names and settings paths.
- Verified the offscreen welcome drawing, ten translations, three launcher
  tests and 29 rendering tests. See Tests on GitHub for Xvfb UI verification.
  No visible macOS desktop session was started.
## Visualization migration - 2026-12-18

- Imported p4vasp gtk4 through 8a0cf69 with history under viewer/ in
  4dc86ba. Keep its GPL notices and process boundary. Use bin/q-robot
  view or render, docs/visualization.md and tests/test_visualization.py.
- 136 Q-Robot tests and 29 viewer rendering tests passed locally. Verified
  a synthetic water PNG and macOS GTK4, native and OpenGL imports. No
  local desktop window was opened. Check the Tests workflow for Xvfb.
- Use Q-Robot for viewer updates. The migration retires the standalone
  gtk4 branch without changing p4vasp-py3. Preserve the external backup.

## Current Summary - 2026-12-18 (public integration)

- Merged public qrob maintenance through 9af693a, preserving the grouped layout.
  Carried over the test workflow, GUI dependency updates and POTCAR ignores.
- Added input, output, dependency and effect metadata for all 80 names in
  actions_py/registry.py. bin/q-robot supports --read-only and handles lone
  help requests without executing scripts. See docs/agents.md.
- Fixed error exits for mesh, band and structure tools and incomplete magnetic
  tables. Updated incar_gui/app.py, build_spec.spec and the build workflow
  to include resources and run offline package checks.
- Local Python 3.14 validation in a fresh environment passed 133 tests, all
  80 help and preview checks and a macOS bundle self-test. No live VASP,
  Slurm, licensed POTCAR or real Bader run. No sibling repository changes.
- Published 1fbded6 to public q-robot main. GitHub Tests passed, and the
  Ubuntu and macOS packaged GUI checks passed. Updated both workflows to
  pinned Node 24 actions after GitHub flagged the previous runtime.
- For a release check, verify Tests and Build Executables for the current
  main commit. Sibling repository archiving and renaming remain separate.

## Previous Summary - 2026-12-18 (cleanup)

- Cleanup after merge f42fae3. The local tag archive/before-cleanup preserves
  legacy/, deprecated/, friends/vtst/ and update.sh. See docs/migration.md.
- Moved 72 main commands into six actions/ groups and four research tools
  into extensions/. Retained old paths with relative links and four wrappers.
  Updated bin/q-robot, actions_py/registry.py, handoff and usage instructions.
- Removed eight unused helpers, shared input detection in brain/poscar.py,
  corrected six false success cases and protected POTCAR assembly and backups.
  Bader cleanup is opt-in. The scheduler status contract remains unchanged.
- Local Python 3.14 checks passed 121 tests. Compared sample site JSON and CSV,
  d-band and default INCAR results with the previous implementation. Tests
  used mock queue and Bader commands and synthetic potentials. No live
  scheduler, VASP, GUI, licensed potentials or remote publication tested.
- Next, review `bin/q-robot list --all --json` and the migration guide before
  publication. The sibling projects and GitHub repositories remain unchanged.

## Previous Summary - 2026-12-18 (merge)

- Integrated qrob c88104c and its three local executable-script fixes into
  q-robot 83ff36a. Active actions and brain come from qrob. Older utilities
  and manuals live in legacy/. Historical QRob notes below describe the source.
- Added bin/q-robot, actions_py/catalog.py, tests/test_cli.py, pytest.ini and
  updated installation, README, agent and handoff guidance. Fixed padded
  restart suffixes on macOS in actions_bash/save_calculations.sh.
- brain/lattice.py now reports the full area of the first two cell vectors
  instead of the signed z projection. Regression checked with primitive fcc Cu.
- Local synthetic checks with Python 3.14 passed 105 tests. No live cluster,
  VASP, Slurm, GUI or private POTCAR validation. No GitHub changes.
- Next, review the local merge before publishing. Run bin/q-robot list --json
  and python -m pytest -q from this checkout.

## Previous Summary - 2026-12-06

- Latest change: systematic script review and upgrade (branch
  `upgrade/2026-12-script-review`), fast-forward merged into main and pushed
  to origin/main at the user's request on 2026-12-06 (1c14734..0311fbf). Details in the
  2026-12-06 task log entry. Results that change scientific output:
  get_mag.py values halved (old values were doubled); thermochemistry keeps
  degenerate modes and counts NWRITE=3 repeats once; Campbell-Sellers sign
  and units fixed; get_species_entropy computes G = E + ZPE - TS; ML_ICRITERIA
  now really written; xml2mlab writes Cartesian, element-grouped positions;
  GUI MAGMOM = database value x 1.3 like the CLI; vtotav axis spacing L/N.
- Second pass (same day) fixed the items previously left open: gas
  molecules split by PBC are rejoined before IdealGasThermo; job record path;
  journal dict path; switch_atoms CLI; GUI LVDW; xdatcar import side effect;
  tracked junk files untracked.
- Evidence: synthetic tests only (90 passed). No cluster, VASP, Slurm or
  real ML_AB validation.
- Merged into main on 2026-12-06 (no merge decision pending).
- Next: regenerate/check ML_AB
  files made by the old xml2mlab.py; on the cluster, existing job records in
  ~/bin/Q_robot/reports are still read until <repo>/reports/job_list.txt exists.

## Previous Summary - 2026-10-30

- Latest change: moved the standalone get_potcars.py from actions_py/ to
  a private folder outside QRob at the user's request. The earlier
  location described below is historical; QRob no longer contains the script.
  HANDOFF.md, command usage, and the input-preparation skill reference its
  external location. Its contents and executable permissions are unchanged.
- Target project: QRob. APARE documentation supplied workflow ideas only; no
  APARE files were edited. Current task is documentation and handoff maintenance,
  not MKM modeling or cluster execution.
- Added a startup/finish protocol in AGENTS.md, HANDOFF.md, and restart_ai.md.
  Updated the two local skills and actions_py/USAGE.md to reflect current tools.
- At handoff setup, actions_py/get_potcars.py was a user-requested standalone utility and
  was already untracked at this task's start. Keep its existing implementation;
  do not mistake it for an unrelated file to delete. It uses only the standard
  library, with an editable Anvil POTCAR_DIR, explicit order or POSCAR/00/POSCAR
  input, and exact-name then _sv lookup for bare elements.
- Python 3.5-3.10 compatibility is a requirement for that standalone script.
  Earlier session checks reported 3.5 grammar and synthetic concatenation checks,
  not execution under every supported interpreter or an Anvil library check.
  The full repository environment recipe selects Python 3.11.
- Existing reformat.py trims output after the expected atom coordinates,
  preserving selective-dynamics flags; optional trailing velocity data is omitted.
  It currently warns if trimming fails, so inspect warnings before assuming a
  clean output. This behavior was inspected, not changed in this task.
- Next: follow the user's next QRob task. No calculation or resubmission is
  pending from this documentation work. Remote scheduler/library availability
  and filesystem permissions have not been checked.

## Task Log

### 2026-12-17 - Public repository maintenance

- Executor: Claude Code (Opus 5.5), user request to review and update the
  public repository; user chose all six proposed items. Delivered as a pull
  request, not pushed to main.
- incar_gui/requirements.txt: Flask 2.3.3 -> 3.1.3, Werkzeug 2.3.7 -> 3.1.9
  (Werkzeug releases before 3.0.6 have published security fixes). Checked
  with Flask's test client: GET routes, INCAR generation and download.
- README.md added (overview and links to existing docs).
- .github/workflows: new tests.yml runs pytest on Python 3.11; build.yml
  uses actions/checkout@v4 and actions/setup-python@v5.
- .update-log.txt untracked and ignored; stray .gitignore lines removed.
- Personal and private paths in HANDOFF.md, USAGE.md, the inputs skill,
  INSTALL.md, get_dimer.py and this file replaced with general examples.
  INSTALL.md now points at install/ and actions_py/actions_bash.
  brain/potcar.py still searches ~/bin/qrob_private/books (code unchanged).
- Evidence: py_compile and local pytest only; no cluster or VASP run.

### 2026-12-06 - Systematic Script Review and Upgrade

- Executor: Claude Code (Opus 5.5), user request "把qrob的所有脚本认真读一遍。然后系统性升级。"
- Shared parsers (brain/outcar.py): new `get_vibrational_modes()` (one complete
  mode block, degeneracy kept) and `get_total_magnetization()` (tot column).
- Thermochemistry: zpe.py, zpe.sh, entropy.py (rewritten; undefined `Tem` bug),
  get_entropy.py (Campbell-Sellers now 0.70 S - 3.3 kB in eV/K; was + R in
  J/mol/K), get_species_entropy.py (G = E + ZPE - TS; old code added TS),
  get_GS_species.py, get_G_NxHy.py (main guard, species validation).
- Magnetism/INCAR: get_mag.py, update_incar.py, get_mag.sh (CONTCAR first);
  brain/incar.py (ML_ICRITERI typo -> ML_ICRITERIA, duplicate NSW in mlmd,
  freq_update no longer mutates global NCORE dict, exact-keyword
  incar_alter/incar_delete, `magmom_string()` with MAGMOM_SCALE=1.3);
  incar_gui/app.py MAGMOM endpoint uses `magmom_string()`.
- Structures: cssm.py and brain/lattice.bottom() rewritten with ASE; xps.py
  rewritten with ASE; rotate.py missing `print_rotate`; get_top_sites.py
  UnboundLocalError and heavy unused imports; ring_count.py CLI;
  cell_convert.py warns on angle changes.
- Other: brain/kpoints.py (import-time POSCAR read, Py3 `//`, read_ibzkpt arg);
  vtotav.py (spacing L/N, direction default); wf_plot.py (final E-fermi);
  dcenter.py (clear range errors; exclusive end kept); brain/ml_ab.py
  (Cartesian, element-grouped positions/forces); brain/journal.py (broken
  import, 3 abbreviations); brain/potcar.py (no eval); job_path.py (Py3
  wrapper of brain.job.get_path); registry.py entries corrected;
  save_calculations.sh (no overwrite, exit 1 if nothing saved); get_ts.sh
  (numeric sort).
- Archived to deprecated/ (git mv, staged): job_check.py, rotate_gas.py,
  get_intact_mol.py.
- Docs: actions_py/USAGE.md, manual/py_usage.md, manual/bash_usage.md, HANDOFF.md.
- Evidence (synthetic): baseline 63 passed -> 85 passed with
  `python -m pytest tests` (device: this
  WSL2 machine, 2026-12-06); 21 of 22 new tests fail against the original
  code; `bash -n` on changed shell scripts; GUI smoke test with base python3
  (flask 3.1.3): calculate-magmom for Fe2O returned `2*3.28...  1*0.0216...`.
- Limits: no live Slurm/VASP check; ML_AB change not compared with a
  VASP-written ML_AB (medium confidence); flask absent in qrob env.
- Not fixed (noted): tracked junk (`brain/__pycache__/*.pyc`,
  `.ipynb_checkpoints`, `.DS_Store`); brain/job.py DEFAULT_REPORT points to
  legacy ~/bin/Q_robot; gas CONTCAR may be split by PBC before IdealGasThermo;
  switch_atoms.py argument naming; GUI D3 presets set obsolete LVDW;
  xdatcar.py runs at import; get_pdf_infor.py untouched.
- Next command: `python -m pytest tests -q`

### 2026-12-06 - Second Pass: Previously Noted Issues (user: "直接修改，然后提交分支")

- Executor: Claude Code (Opus 5.5). Branch `upgrade/2026-12-script-review`.
- brain/lattice.py `make_molecule_whole()`: rejoins PBC-split gas molecules
  (bond graph from atom 0, minimum image for the rest), used by
  get_GS_species.py, get_G_NxHy.py, get_entropy.py before IdealGasThermo.
  Affects rotational entropy only when the CONTCAR molecule was split.
- brain/job.py: report = $QROB_JOB_REPORT, else <repo>/reports/job_list.txt;
  legacy ~/bin/Q_robot/reports/job_list.txt used if it exists and the new one
  does not. reports/ is git-ignored.
- brain/journal.py: dictionary from $QROB_JA_DICT or
  <repo>/books/books_have_read/my_ja_dict.txt (old /home/robot path dropped).
- actions_py/switch_atoms.py: `INDEX_A INDEX_B` swap; four-argument form
  checks the given elements are the current ones (same result as the old
  code for that use; the old manual described the opposite and now errors);
  `--set I=ELE`; `-i/-o`.
- incar_gui/task_config.json: LVDW removed from D3-0/D3-BJ/D4 (IVDW kept).
- brain/xdatcar.py: no import-time file read; functions take `path`, cached.
- Untracked (git rm --cached, files kept on disk): .DS_Store,
  brain/.ipynb_checkpoints/..., brain/__pycache__/lattice.cpython-312.pyc;
  .gitignore adds .DS_Store and reports/.
- Evidence: 90 passed (5 new tests); GUI index 200 with base python3.
- Still open: ML_AB vs VASP check.
- Later the same day: deleted actions_py/get_pdf_infor.py at the user's
  request (no longer used; literature handled with AI tools). It had no
  importers or registry entry; recoverable from git history (commit 119a3a8).

### 2026-10-30 - Move Standalone POTCAR Utility

- Executor: Codex, user-requested move to a private folder outside QRob.
  Destination directory existed and no destination script was present.
- Moved the script without editing its contents; updated QRob navigation, usage,
  and skill references. No calculation inputs or scientific settings changed.
- Validation: destination exists with executable permissions, source no longer
  exists, and git diff --check passed.
- Next use: `python3 /path/to/get_potcars.py Fe C H O` from
  the intended calculation directory. No POTCAR generation was run for this move.

### 2026-10-30 - Establish QRob Handoff and Memory

- Executor: Codex, at the user's request to improve QRob using APARE's Markdown
  organization as a reference. Read QRob rules, both local skills, usage,
  environment snippets, relevant command implementations, and test layout.
- Added HANDOFF.md (navigation and cross-device steps), this memory, and
  restart_ai.md (startup pointer). Extended AGENTS.md with startup, completion,
  reuse, provenance, and device-state rules. Updated both skills with concrete
  task checks and documented standalone POTCAR use in actions_py/USAGE.md.
- Borrowed APARE's separation of rules, shared state, handoff navigation, and
  reusable skills. Did not transfer its scientific settings or result status.
  The interrupted APARE review left temporary copies in
  /tmp/apare-handoff-review; they are not QRob state and need not be resumed.
- Validation: git diff --check passed; all 12 local Markdown links across the
  seven edited/new documents resolved, code fences were balanced, and both
  skills retained their name/description headers. These are documentation
  checks; no Python regression suite or physical calculation was run.
  No code, calculation inputs, generated results, shell profiles, or permissions
  changed.
- Next read-only command from the checkout: `git diff --check`.
  Live Anvil execution and multi-version Python testing remain outside this
  documentation task; no numerical acceptance claim is made.
