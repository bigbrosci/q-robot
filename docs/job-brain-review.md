# Job scripts and scientific helpers

Review date 2026-12-20. Scope covers every script in `actions/jobs/` and every Python module in `brain/`. The review used local code, call sites and tests. The new fixtures simulate Slurm and use small synthetic VASP files. Production scheduler behavior, real materials and large trajectory performance remain unverified.

## Building a skill

Start with [read-only inspection](agents.md#job-inspection). A skill should record the resolved calculation path, queue observation, file evidence and any error. If the queue check fails, stop. If a job is listed, leave its calculation alone. If a check is skipped or the evidence conflicts, report the uncertainty. Recheck before any authorized file operation. An empty queue result covers only the selected user, directory and instant.

For Python callers use `brain.job.inspect_calculation(path).as_dict()`. The inspector needs only the standard library. For numerical work, prefer functions with explicit inputs such as `gamma_mesh(lengths, density)`, `read_band_energies(path, spin="down")` and `fit_linear_series(x, y)`. Keep plotting, writing files and scheduler operations separate from numerical decisions. Use the launcher with an explicit working directory for older commands that expect conventional filenames.

## Job scripts

| Script | Disposition and limits |
| --- | --- |
| job_status.py | Added a read-only report with a versioned JSON format. It inspects one folder and never appends tracking lists. |
| check_converge.py | Shares the inspector. Preserves list writes and automation codes. A missing OUTCAR can still produce the legacy scratch classification. |
| job_path.py | Reports failed lookups and ambiguous prefixes. It refreshes a local cache, so use it only when writes are appropriate. Historical IDs can be reused. |
| ej.sh | Removed the GNU grep dependency. Handles spaces in standard multiline scontrol output and rejects multiple working directories. Interactive use only. |
| save_calculations.sh | Validates suffix, file types, destination collisions and a nonempty restart geometry before moving files. Stops on move failure. A nonempty file can still be incomplete. Multiple moves do not form one transaction. |
| rmall.sh | Narrowed broad file prefixes including PRO*, which matched PROJECT_MEMORY.md. Cleanup remains recursive and includes generic logs. Review the script's own dry run in the exact target folder before authorized deletion. |
| bk.sh | Retained temporary archive creation and no-clobber publication. Check the archive and restore path independently before relying on a backup. |
| autocheck.sh | Retained the existing submission policy. Requires Bash 4 or newer for associative arrays. Even --once may submit. Submission errors can be ignored by the loop. Before agent use, add a mocked submission harness, bounded retries, duplicate prevention and persistent job receipts. |

## Python modules

| Module | Disposition and limits |
| --- | --- |
| job | Shared queue inspection, command timeout, malformed-record checks, last completed OSZICAR step and atomic job-record replacement. Concurrent cache writers still need coordination. Prefer inspect_calculation over historical cache-based status helpers. |
| outcar | Preserved streaming and reverse readers and exposed whether NSW was present. Keep energy(sigma→0) and TOTEN separate. The historical convergence rule uses NSW and markers across the file. Concatenated runs, MD and unusual stopping criteria need independent review. |
| lattice | ASE minimum-image geometry handles skew cells. Cartesian inputs and distances are in Å. Keep specialized editing helpers until tests cover atom order and constraints. |
| kpoints | ASE reads cell lengths. Validated Gamma meshes preserve the existing density rule with a minimum of one point per axis. Line paths now pair endpoints independently of blank lines. k_add distances retain their original coordinate convention. |
| eigenval | Validates block sizes and spin columns before optional pymatgen parsing. NumPy fallback for minimal installations. HSE selection retains zero-weight points in file order. The legacy band export still uses spin up. |
| data | Replaced executable dictionary loading with literal parsing and scoped file reads and writes. Retained scientific tables. Prefer JSON for new records. |
| data_analysis | Validates paired finite regression samples and imports plotting only for plots. The legacy NEB plot can skip missing images and interpolate. Use the discrete profile for numerical reporting. |
| doscar | Replaced wildcard imports. Preserve current orbital mapping pending fixtures covering projected, total, spin and noncollinear layouts. |
| vasprun | Bounded XML cache now tracks file versions. Retained streaming and optional recovery for partial XML. Recovery alone cannot establish completion. |
| xdatcar | Bounded cache follows replacements and appends. Counts complete blocks by row count and checks frame bounds. Still assumes fixed cell and loads the file into memory. Add streaming for long trajectories. |
| incar | Retained task presets and curated magnetic moments. Compare generated inputs against representative calculations before changing defaults. |
| poscar | Retained ASE-based structure handling. Further conversion changes need round-trip tests for species order, selective dynamics and coordinate conventions. |
| potcar | Retained ordered component assembly and temporary output. Verify species order, library provenance and local availability before use. |
| neb | Retained discrete relative energies and barriers using the shared energy reader. A profile does not establish image convergence. |
| ml_ab | Retained specialized training-data parsing and serialization. Require round-trip fixtures for forces, stress, units and CTIFOR before replacement. |
| journal | Bibliography utilities are independent of job triage. Separate printed output from parsing if exposed to a future skill. |

## Reproducible checks

Run the following from the repository root in the scientific environment.

```bash
python -m pytest -q tests/test_job_inspection.py tests/test_brain_modernization.py tests/test_outcar_readers.py
python -m pytest -q tests
for file in actions/jobs/*.sh; do bash -n "$file" || exit 1; done
```
