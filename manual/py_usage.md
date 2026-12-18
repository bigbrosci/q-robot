# Python helper scripts

The `actions_py/` folder gathers the Python utilities that wrap the `brain/` knowledge into runnable tools. Each script is a portable CLI (shebang + bootstrap) so that once your `qrob` environment is activated and `~/bin/qrob/actions_py` is on `PATH`, you can run them directly (for example `get_incar.py dftd2 ispin`). Every script imports `actions_py.bootstrap.ensure_repo_root()` so it knows how to reach the shared `brain` modules regardless of the current directory.

## 中文说明
`actions_py/` 中的 Python 工具继承了 `brain/` 的模型与参数字典，通过 shebang + `ensure_repo_root()` 实现跨目录执行。激活 `qrob` 环境并将 `actions_py/` 目录加入 `PATH` 后，就能在任何含 VASP 文件的目录里通过脚本名称快速生成 INCAR、处理 POSCAR、提取磁矩等常见任务。

## Running the helpers

1. Activate the `qrob` Conda environment (see `manual/qrob_env.yml`).
2. Add `~/bin/qrob/actions_py` (or wherever the repo lives) to `PATH` so the scripts behave like standard commands.
3. Run a helper from a job directory that contains the expected input files (`POSCAR`, `OUTCAR`, etc.).
4. If a script requires ASE, NumPy, or SciPy, install them inside the `qrob` environment (the README for each GUI lists extras if needed).

## Script reference

### Bootstrapping & metadata

- `bootstrap.py` – adds the repo root to `sys.path`. It runs automatically inside every helper and does not need to be invoked directly.
- `registry.py` – exposes structured metadata (description, usage, required files) for the other helpers; useful when introspecting scripts from automation.
- `atom_selector.py` – compatibility shim that re-exports `brain.poscar.parse_atom_targets` so other scripts can parse element names and index lists with a simple import.

### Surface & POSCAR editing

- `bottom.py` – reads `POSCAR`/`CONTCAR`, shifts the structure so the lowest atom is at a fixed Z (default +0.1 Å), and writes `_bottomed` output; add `--set-c-vacuum 15` to also reset the `c` vector to `z_max + 15 Å`, which replaces the old `bottom_slab.py` behavior.
- `center_atoms.py` – centers and wraps the atoms in a POSCAR to the cell center; usage: `center_atoms.py POSCAR` and the script writes `POSCAR_centered`.
- `cssm.py` – builds close-packed slabs with ASE (bcc 110, hcp 0001, fcc 111) using lattice data in `brain.data.dict_metals`; run `cssm.py METAL [N]`. The bottom two layers are fixed and the slab starts at z = 0.
- `expand.py` – expands a VASP cell by integer multiples; call `expand.py POSCAR Nx Ny Nz` to produce `POSCARex` with the enlarged supercell.
- `move_atoms.py` – copies atom subsets from `file_from` to `file_to` (e.g., transfer adsorbates between slabs); invoke via `move_atoms.py POSCAR_small POSCAR_large C H 12`.
- `move_slab.py` – adjusts a slab so the bottom atom is at `z≈0.2 Å` and adds 15 Å vacuum on top; run `move_slab.py` (it reads `POSCAR` and writes `POSCAR_new`).
- `translate.py` – apply a translation vector or move specific atoms; pass `-x`, `-y`, `-z` or use point pairs `-a` / `-b` with `-s` to select atoms.
- `swap_atoms.py` – unified atom-position swapping helper. Use `within` to swap two atoms inside one POSCAR, or `between` to copy positions from one file into another. Examples:
  - `swap_atoms.py within 3 8 -i POSCAR -o POSCAR_swapped`
  - `swap_atoms.py between -A POSCAR_A -B POSCAR_B -s 1 2 -f 5 6`
- `switch_atoms.py` – swap the elements of two atoms (0-based): `switch_atoms.py 7 19`, or `switch_atoms.py 7 Mo 19 Ni` which first checks that atom 7 is Mo and atom 19 is Ni (result: 7 = Ni, 19 = Mo; same as the old code). `--set 7=Ni` sets elements explicitly; `-i/-o` choose files (default `POSCAR` → `POSCAR_switched`).
- `reformat.py` – convert coordinates between direct and cartesian; usage `reformat.py POSCAR d` (or `c`) and the output file is named `<input>_direct` (or `_cartesian`).
- `sort_atoms.py` – unified atom-sorting helper. Use `--mode element` to group by element, `--mode z` to sort all atoms by Cartesian `z`, or `--mode z-within-element` to sort by `z` inside each element group. Examples:
  - `sort_atoms.py -i POSCAR --mode element --elements Fe C H O`
  - `sort_atoms.py -i POSCAR --mode z`
  - `sort_atoms.py -i POSCAR --mode z-within-element --elements Ni C H O`
- `delete_atoms.py` – unified atom-deletion helper. It removes atoms by element, index/range, and can also delete H atoms beyond a cutoff from an anchor element. Examples:
  - `delete_atoms.py POSCAR C 0 5`
  - `delete_atoms.py POSCAR C 0-2`
  - `delete_atoms.py POSCAR --delete-far-h --anchor-element N --distance-cutoff 1.5`
- `fix_atoms.py` – unified selective-dynamics helper. It can select atoms by index/range, element, bottom layers, and Cartesian `z` cutoff in one command. Examples:
  - `fix_atoms.py -i POSCAR --indices 0-5 --flags FFF`
  - `fix_atoms.py -i POSCAR --elements C O --flags TTF`
  - `fix_atoms.py -i POSCAR --layers 2 --layer-threshold 0.5 --flags FFF`
  - `fix_atoms.py -i POSCAR --z-below 8.0 --flags FFF`
- `frequency_correction.py` – (still experimental) inspects `OUTCAR` frequencies, identifies the largest imaginary mode, and rewrites the structure for subsequent calculations.
- `xyz_to_poscar.py` – convert an `.xyz` file to `POSCAR`; usage: `xyz_to_poscar.py molecule.xyz [OUTPOSCAR]`.

### Calculators & utilities

- `get_incar.py` – unified INCAR entrypoint. Pass keywords like `freq`, `dftd2`, `ispin`, `neb`, or `--list` to build an `INCAR`; run it without arguments to launch the Flask GUI.
- `check_converge.py FOLDER` – first report whether the calculation directory is still present in Slurm. Running/pending jobs are left untouched; jobs no longer in the queue are classified from `OUTCAR` and the last 100 lines of `vasp.log`. Results are appended to `check_results.txt`, the good/bad and rerun/scratch lists, and killed jobs are also added to `failed_list.txt`. Use `--skip-slurm` only when intentionally checking output off-cluster.
- `get_abc.py` – reads `POSCAR`/`CONTCAR` and prints the lattice lengths, face areas, and volume.
- `kp.py` – generates `KPOINTS` from `POSCAR` or hand-crafted meshes; run `kp.py` in a folder with `POSCAR` and let the default mesh (3×3×1) or existing file drive the output.
- `pp.py` – build `POTCAR` fragments by reading the local `POSCAR`; just run `pp.py` and it will select the required potentials from `brain.potcar`.
- `ncore.py` – add or update `NCORE` in `INCAR` for non-frequency jobs. Run `ncore.py` to add `NCORE = 8` when missing, or `ncore.py 16` to set a custom value.
- `plot_dft.py` – lightweight front-end for shared DFT plotting helpers. Use `plot_dft.py --type linear -i data.csv` for linear regressions or `plot_dft.py --type neb --name JOBNAME` to visualize NEB energies. It supports `--dirs` to specify subdirectories.
- `vtotav.py` – average a LOCPOT/CHGCAR file along a direction to produce one-dimensional curves; call `vtotav.py LOCPOT z`.
- `dos_extract.py` – sum DOS for selected atoms/orbitals by reading `DOSCAR` and `POSCAR`; usage `dos_extract.py C s DOS_out.dat` (select atoms and output file name).
- `dcenter.py` – integrate `.dat` files (e.g., produced by `dos_extract.py`) to compute d-band center between a start/end energy.
- `get_dimer.py` – prepare the POSCAR needed for a dimer calculation after a frequency run (requires `IBRION=5`; `NWRITE=3` is optional); simply run `get_dimer.py` to generate the IDM-friendly structure.
- `get_dis_AB.py` – print the distance between two atom indices: `get_dis_AB.py 0 3`.
- `get_metal_bulk.py` – generate fcc, bcc, or hcp metal bulk structures with ASE. Examples: `get_metal_bulk.py Pt fcc --a 3.92`, `get_metal_bulk.py Fe bcc --a 2.87`, or `get_metal_bulk.py Ru hcp --a 2.706 --c 4.282`.
- `bm.py` – fit Birch–Murnaghan data; supply a CSV with lattice parameter and energy columns (for example, `bm.py data.csv`).
- `get_bader.py` – unified Bader-charge helper. It parses `ACF.dat`, `POTCAR`, and `POSCAR`, writes `bader_all.csv` plus `bader_charges.dat`, and can print selected atoms by element or atom index/range.
- `get_bandgap.py` – compute band-edge energies from `OUTCAR`/`EIGENVAL`; pass optional directory/`;g` to tune the Fermi level.
- `get_mag.py` & `get_mag_ase.py` – print per-atom magnetizations; the former reports the `tot` column via `brain.outcar.get_total_magnetization` (can take element/index selectors), while the latter relies purely on ASE and supports `--outcar`, `--index`, and JSON/text outputs.
- `get_mass_center.py` – calculate the center of mass from `POSCAR`/`CONTCAR`, optionally write a `DIPOL` line back into an `INCAR` file.
- `zpe.py` – unified ZPE helper for `OUTCAR`. By default it prints the zero-point energy in eV, and it can also report the Helmholtz correction at a chosen temperature with `--temperature` plus any imaginary modes with `--show-imag`.

### 中文说明
本节列出的脚本包含结构编辑（`translate.py` / `move_slab.py`）、参数生成（`get_incar.py`, `kp.py`）、物理分析（`get_bader.py`, `zpe.py`）等场景。若添加新工具，请在 `actions_py/` 新建脚本、使用 `ensure_repo_root()` 并同步更新本手册。

## Merged legacy helpers

The local merge adds a larger legacy toolbox into `actions_py/`. Many of these scripts predate the newer curated wrappers, so their CLIs are less uniform, but they are now kept in the clone because they add useful structure editing, slab building, analysis, and literature helpers.

### Structure building & geometry editing

- `add.py` – add one structure or fragment onto another POSCAR-like geometry.
- `add_NH3_bri.py` – place an `NH3` adsorbate on a bridge site.
- `add_NH3_hollow.py` – place an `NH3` adsorbate on a hollow site.
- `add_NH3_top.py` – place an `NH3` adsorbate on a top site.
- `add_thiol_top.py` – place a thiol-like adsorbate on a top site.
- `add_top.py` – add an adsorbate to a top site on a slab.
- `cart2dire.py` – convert Cartesian coordinates to direct coordinates using ASE; by default it writes `<input>_direct`, or use `--in-place` to overwrite after creating a backup.
- `cart2dire_original.py` – preserved math-based reference version that shows the manual Cartesian → direct conversion logic step by step.
- `cell_convert.py` – normalize a VASP cell into a simpler orientation. Use `--mode ab-plane` to keep the original `a-b` angle while aligning `c` to `z`, or `--mode diagonal` to build a fully orthogonal box with the same lattice-vector lengths.
- `contcar_to_mol.py` – extract a molecule-like fragment from `CONTCAR`.
- `dihedral.py` – calculate or inspect a dihedral angle from selected atoms.
- `dire2cart.py` – convert direct coordinates to Cartesian coordinates.
- `get_active_sites.py` – identify likely adsorption sites on a surface structure.
- `deprecated/get_intact_mol.py` – archived; requires the legacy `lignin_ga` module.
- `get_poscar.py` – generate or rewrite a `POSCAR` from intermediate data.
- `get_poscar_from_g09.py` – convert Gaussian output into a VASP `POSCAR`.
- `get_slab.py` – build a slab model from a bulk structure.
- `get_top_sites.py` – enumerate top-site adsorption positions on a surface.
- `get_z.py` – report z-coordinate information for selected atoms or layers.
- `hbond_correct.py` – apply geometry corrections for hydrogen-bonded structures.
- `merge.py` – merge two structures or datasets into a combined output.
- `rotate.py` – rotate a structure or selected atoms.
- `deprecated/rotate_gas.py` – archived; requires the legacy `gpm` module.
- `switch_layers.py` – exchange or relabel slab layers.
- `wrap_atoms.py` – wrap atoms back into the unit cell.
- `xyz2mol.py` – convert XYZ coordinates into a molecule representation for downstream workflows.

### Analysis, energetics, and data extraction

- `calc_NH.py` – compute N-H related geometric or energetic descriptors.
- `calc_NH_bond.py` – measure or analyze N-H bond lengths.
- `check.py` – run a compact status or sanity check on common VASP outputs.
- `check_bad_geos.py` – flag problematic or distorted geometries.
- `check_data.py` – validate simple tabular or calculation data files.
- `check_geo.py` – inspect geometry consistency for a single structure.
- `check_geo_Ru.py` – geometry checker specialized for Ru systems.
- `check_geos.py` – batch-check many geometry folders from one command.
- `d2_dic.py` – expose DFT-D2 correction constants or lookup data.
- `entropy.py` – harmonic vibrational S, TS and ZPE from a frequency OUTCAR: `entropy.py [T] [-i OUTCAR] [--gas]` (`--gas` drops the six lowest real modes).
- `get_G_NxHy.py` – free-energy terms for NxHy species: `get_G_NxHy.py SPECIES_DIR [T=400]` (gas or surf only).
- `get_bib.py` – extract bibliography information from stored references.
- `get_data_infor.py` – collect summary information from calculation outputs.
- `deprecated/get_energy.py` – archived Gaussian-log energy utility; requires the legacy `gpm` module.
- `get_entropy.py` – gas ZPE, T·S_gas and Campbell–Sellers T·S_ads (0.70 S_gas − 3.3 k_B) from `./OUTCAR` and `./freq/`; options `--temperature --pressure --geometry --symmetry --spin` (defaults: NH3).
- `get_file_name_from_log.py` – recover referenced file names from log files.
- `get_gas_N2.py` – prepare or analyze gas-phase `N2` reference calculations.
- `get_species_entropy.py` – harmonic G = E + ZPE − TS of an adsorbate from `./OUTCAR` and `./freq/OUTCAR`; `--temperature`.
- `deprecated/job_check.py` – archived (PBS auto-qsub, broken); use `autocheck.sh`.
- `job_path.py` – print the working directory of a Slurm job ID (wraps `brain.job.get_path`).
- `linear_fit.py` – run a simple linear regression on tabulated data.
- `model_sim.py` – compare model outputs or calculate similarity metrics.
- `overlap.py` – compute overlap-like metrics between datasets or structures.
- `plot_lienar.py` – lightweight wrapper around the shared linear-fit plotting helper.
- `plot_neb.py` – lightweight wrapper around the shared NEB plotting helper.
- `ring_count.py` – count ring motifs: `ring_count.py [structure] [-o OUT] [--cutoff]`.
- `wplot.py` – unified work-function plotting helper. Use the default `--mode locpot-z` to plot `LOCPOT_Z` from `vtotav.py`, or `--mode locpot` to compute and plot the planar-average potential directly from `LOCPOT` and `OUTCAR`.
- `xps.py` – write a core-level-shift POSCAR with the excited atom moved to its own leading species block.

### Electronic-structure setup

- `xml2mlab.py` – convert one or more `vasprun.xml` files into an `ML_AB`-style training dataset for VASP on-the-fly machine learning.
- `mlab_merge.py` – merge one or more existing `ML_AB` files into a single combined dataset.
- `hseband.py` – prepare inputs for HSE band-structure calculations.
- `hsekpoints.py` – generate HSE-friendly `KPOINTS`.
- `id_to_cif.py` – fetch or convert a material identifier into a CIF file.
- `in.py` – legacy INCAR generation shortcut.
- `md.py` – helper for molecular dynamics style VASP setups.
- `nscf_pdos.py` – prepare non-self-consistent PDOS calculations.
- `pbeband.py` – prepare PBE band-structure calculations.
- `pbekpoints.py` – generate PBE band-structure `KPOINTS`.

### Literature and project utilities

- `bibreader.py` – read and search locally stored bibliography entries.

### Notes for merged scripts

- Exact flags vary more than in the curated helpers above; if a merged script is unfamiliar, run it without arguments first or inspect its header for the original usage text.
- These scripts were preserved because they are still useful, not because they all share the same interface standard.

## Notes

- Many scripts assume the standard VASP outputs (`POSCAR`, `OUTCAR`, `DOSCAR`, `CONTCAR`, `EIGENVAL`). Keep a backup before overwriting anything in place.
- If you want to add a new helper, add the CLI under `actions_py/`, import `ensure_repo_root()`, and document the usage here so collaborators know where to look.
- This manual replaces the former `actions_py/USAGE.md` and centralizes the documentation for both Python and Bash helpers (see `manual/bash_usage.md`).

### 中文提示
常见脚本依赖 `POSCAR`/`OUTCAR` 等 VASP 文件，新增工具时请保持与 `brain/` 数据一致，并在本手册留下说明，方便团队查阅。
