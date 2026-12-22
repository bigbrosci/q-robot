# Q-Robot Web

Run `qr web` to open Q-Robot Community on the Welcome page in the default browser.
Use `qr web --path` to locate the page. You can also copy the complete
`web/` directory to another computer and open `index.html` directly. Use
a current browser with WebGL enabled. No server, login or installation is
required for the copied folder.

The sidebar follows the desktop Community order. On compact screens use
the menu button. Scripts and Resources are searchable offline. Shortcuts
lists browser controls. Support includes group contacts. Modeling, Inputs
Prep., Run, Analysis and AI assistant are disabled previews. Activate explains
the desktop steps. No license code or registration ID is collected online.

If a “Connecting…” box follows the pointer, compare `qr web --guest` in
Chrome or Chromium with the default browser. Move the pointer outside the
page too. A popup limited to the regular browser suggests a profile or
extension issue. If it follows the pointer onto the desktop, check system
utilities. Q-Robot starts locally without a server, loads the graphics
library only when opening Structure, and reports render errors in the
model area.

Open a file or drop it onto the page. Drag to rotate, scroll to zoom, and
select an atom to inspect its **one-based** position in the file and Cartesian
coordinates in Å. The reset button restores the initial view. PNG saves the
rendered scene with any visible atom label. The title and sidebar stay out
of the exported image.

## Catalyst surfaces

The initial example shows CO on Pt(111). Slab mode includes top and side
views, nuclear gaps, surface area and two-atom measurements. Import a
`qr dft` JSON report to view a converted structure and available energy
or force summaries. See [catalysis](catalysis.md) for the index convention,
units, periodicity and limitations.

## Scientific scope

- XYZ uses the first frame with element symbols followed by x, y, z in Å.
  A quoted Lattice field is recognized. Extra columns are ignored.
- POSCAR and CONTCAR require element symbols, counts and Direct or Cartesian
  positions. A scalar scale, negative target volume or three positive scale
  factors are supported. Selective dynamics flags are shown on selection and fully fixed atoms can be dimmed.
  The original file is never changed.
- The formula shows counts in the displayed model. Bonds are inferred from
  the displayed coordinates. Periodic neighbors across cell boundaries
  are not generated. Avoid inferring bond orders or coordination numbers.
- Files are limited to 8 MiB and 10,000 atoms. Complex scenes may be slow.
  For CIF, trajectories and other formats use the desktop viewer.

## Distribution and development

The page reads user-selected files locally. Its content policy blocks outbound
connections. There is no command execution, licensed workspace, cluster
integration or backend. To host a static copy, publish only the HTML, CSS,
JavaScript, SVG, support images and vendor files under `web/`. Keep the license alongside
the renderer. Never serve the repository root or a calculation directory.

The vendored [3Dmol.js](https://3dmol.csb.pitt.edu/doc/) build comes from
[3dmol 3.0.0](https://registry.npmjs.org/3dmol/-/3dmol-3.0.0.tgz),
`package/build/3Dmol-min.js`. Its upstream [license and notices](../web/vendor/LICENSE-3Dmol)
are included. Refresh the offline command and resource index with `python web/build_library.py` after catalog changes. Regenerate bundled examples with `python web/samples.py`
in an ASE environment. Run `python -m pytest -q tests/test_web.py` with
Node available to compare the coordinate conversion against ASE.
