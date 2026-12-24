# Wulff Construction

In desktop **Modeling → Wulff Construction**, select a metal, choose atom
count or diameter in nm, and enter the target. Set the vacuum on each side
in Å (default 8). **Build cluster** opens an editable structure tab. The
result panel lists the candidate sizes in your target units and reports
the selected atom count and diameter. **Save to a new folder** writes the
original POSCAR and wulff.json with the source, energies, lattice parameter,
ASE version, facet layers and size choice. Use Save as POSCAR in the tab
to export subsequent edits. Desktop Modeling follows existing activation
rules. The CLI is available separately.

```bash
qr wulff Cu --atoms 300 -o Cu.vasp
qr wulff Pt --diameter 2.0 --vacuum 10 -o Pt.vasp
```

Omit `-o` for POSCAR in the current directory. Existing files are refused.
Standard output is JSON metadata. Targets are 2–10,000 atoms or 0.1–5 nm.
The actual size can fall outside the target interval. Vacuum is 1–50 Å
per side. Check periodic-image separation for your calculation.

## Physical model

The [metal presets](../viewer/data/wulff.json) use 154 DFT surface energies
in J/m² from [Tran et al., Scientific Data](https://doi.org/10.1038/sdata.2016.80).
The [Dryad dataset](https://doi.org/10.5061/dryad.f2n6f) is available as
[surfaces.json](https://zenodo.org/records/4947711/files/surfaces.json).
Each preset uses one material ID, matched by element and space group
(FCC 225 or BCC 229). The saved metadata lists reconstructed entries.
Only the energies reflect those reconstructions. The initial atomic sites
remain ideal. Lattice constants use [ACS Omega, Table 3a and
3b](https://doi.org/10.1021/acsomega.5c04671), converted from nm to Å.

| Metals | Lattice | Facet families |
| --- | --- | --- |
| Ag, Al, Au, Ir, Ni, Pd, Pt, Rh | FCC | 13 |
| Cu | FCC | 12, excluding (310) |
| Fe, W | BCC | 13 |
| Mo | BCC | 12, excluding (331) |

The 13 possible families are (100), (110), (111), (210), (211), (221),
(310), (311), (320), (321), (322), (331) and (332). The cut includes
all symmetry equivalents of the available families. Some planes may
never intersect the particle, or may coincide after rounding. Missing
families are omitted without estimated energies.

The construction uses ASE cubic clusters. Each facet family advances
at half-integer crossings of the scaled energy divided by its layer
spacing. Searching those crossings brackets the requested size without
removing individual atoms. Only atom-centered, multi-atom clusters are
considered. Smaller sizes win equal absolute errors. For example, 295
beats 330 for a target of 300. Cu gives 321 from 273 and 321 with these presets.

Diameter is the maximum separation between nuclei. For these inversion-
symmetric clusters it equals twice the largest radius. It excludes the
cell padding and atomic radii. The code does not search alternative
centers, explicit surface reconstructions, extra facets, adsorbate coverages or
support interactions. Treat this clean, unrelaxed geometry as a starting
point for DFT. Validate the facet set and relax before drawing conclusions.
