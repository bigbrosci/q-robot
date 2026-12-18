"""Explicit command inventory. Never import individual scripts during discovery."""

from .registry import ACTION_REGISTRY, BASE_DIR

ROOT = BASE_DIR.parent

# Short invocation patterns complement the detailed records in registry.py.
PYTHON = {
    "bm": ("DATA", "Fit a Birch-Murnaghan equation of state."),
    "cart2dire": ("[-i POSCAR] [-o FILE]", "Write Direct coordinates."),
    "cell_convert": ("[-i POSCAR] [--mode ab-plane|diagonal]", "Normalize cell orientation."),
    "center_atoms": ("FILE", "Center and wrap atoms into FILE_centered."),
    "check_converge": ("DIR [--skip-slurm] [--automation]", "Check VASP convergence and record status. Automation codes 10/11/12 mean scratch/rerun/completed."),
    "contcar2mol": ("FILE", "Convert a structure to a molecular representation."),
    "cssm": ("[METAL ...]", "Build metal slab structures."),
    "dcenter": ("FILE [START END]", "Calculate a band center from DOS data."),
    "dire2cart": ("[-i FILE]", "Write Cartesian coordinates."),
    "dos_extract": ("[SELECTION ...] OUTPUT.dat", "Extract density of states from DOSCAR."),
    "entropy": ("[TEMPERATURE] [-i OUTCAR]", "Calculate vibrational entropy."),
    "expand": ("FILE X Y Z", "Repeat a structure into POSCARex."),
    "frequency_correction": ("", "Displace POSCAR along an imaginary mode from OUTCAR."),
    "get_GS": ("SPECIES_DIR", "Write a thermochemistry CSV for one species."),
    "get_G_NxHy": ("SPECIES_DIR [TEMPERATURE]", "Calculate NxHy thermochemistry."),
    "get_abc": ("", "Print cell lengths, area and volume from CONTCAR or POSCAR."),
    "get_bandgap": ("[PATH] [EF]", "Inspect band edges and gap."),
    "get_dimer": ("", "Create POSCAR_dimer with a dimer axis."),
    "get_dis_AB": ("A B", "Measure the distance between two atoms."),
    "get_entropy": ("[--temperature K] [--pressure PA]", "Compute gas entropy. Check geometry, symmetry and spin."),
    "get_gas_N2": ("", "Build POSCAR_N2 from a Ru/N structure."),
    "get_incar": ("--list | TASK ...", "List tasks or generate INCAR. No arguments launch the GUI."),
    "get_mag_ase": ("[-f OUTCAR] [-i INDEX]", "Read magnetization with ASE."),
    "get_mass_center": ("[POSCAR]", "Calculate the center of mass and dipole settings."),
    "get_metal_bulk": ("METAL fcc|bcc|hcp --a A [--c C]", "Write a metal bulk structure to POSCAR."),
    "get_slab": ("METAL", "Write a metal slab to POSCAR."),
    "get_species_entropy": ("[--temperature K]", "Calculate species thermochemistry."),
    "get_top_sites": ("[CALC_DIR]", "Analyze surface adsorption sites."),
    "get_z": ("", "Print z extrema and cell height from CONTCAR or POSCAR."),
    "hseband": ("", "Extract HSE band energies."),
    "hsekpoints": ("", "Write HSE KPOINTS."),
    "in": ("[TASK ...]", "Generate INCAR via the compatibility entrypoint."),
    "job_path": ("JOB_ID", "Look up a Slurm working directory."),
    "kp": ("[NX NY NZ]", "Generate KPOINTS."),
    "linear_fit": ("FILE.csv", "Fit a linear model to CSV columns."),
    "md": ("A B", "Extract atom trajectories from vasprun.xml."),
    "mlab_merge": ("FILE ... [--output FILE]", "Merge ML_AB datasets."),
    "model_sim": ("--input FILE [--nperlayer N]", "Compare structural models."),
    "mol2poscar": ("FILE.mol [--slab FILE]", "Build a VASP structure from a molecule and slab."),
    "move_atoms": ("FROM TO SELECTION ...", "Transfer atom positions between files."),
    "ncore": ("[N]", "Update NCORE in INCAR."),
    "pbeband": ("", "Extract PBE band energies."),
    "pbekpoints": ("", "Generate PBE band path points."),
    "plot_dft": ("--type linear|neb [-i FILE]", "Plot a linear fit or NEB profile."),
    "plot_lienar": ("[-i FILE.csv]", "Plot a linear fit from CSV data."),
    "plot_neb": ("[NAME] [--dirs LIST]", "Plot an NEB energy profile."),
    "reformat": ("FILE [c|d]", "Write Cartesian or Direct coordinates without velocities."),
    "ring_count": ("[STRUCTURE] [-o FILE]", "Count hexagonal rings."),
    "rotate": ("A B TARGET ... DEGREES", "Rotate Cartesian POSCAR atoms about an axis."),
    "sort_atoms": ("[FILE] [ELEMENT ...]", "Reorder atoms by element."),
    "swap_atoms": ("within A B [-i FILE]", "Swap positions within or between structures."),
    "switch_atoms": ("A B", "Exchange two atoms by index."),
    "switch_layers": ("LAYER [LAYER]", "Generate layer exchange candidates."),
    "translate": ("-s TARGET ... [-x X] [-y Y] [-z Z]", "Translate selected POSCAR atoms."),
    "vtotav": ("LOCPOT AXIS", "Calculate a planar potential average."),
    "wf_plot": ("", "Plot the potential and work function."),
    "wrap_atoms": ("FILE", "Wrap atoms into the periodic cell in place."),
    "xml2mlab": ("[DIR ...] [--output FILE]", "Convert vasprun.xml files to ML_AB."),
    "xps": ("INDEX [-i POSCAR]", "Prepare a core-hole calculation."),
    "xyz2mol": ("FILE.xyz", "Infer molecular connectivity with RDKit."),
    "xyz2poscar": ("FILE.xyz [OUTPUT]", "Convert XYZ to POSCAR."),
}

BASH = {
    "autocheck": ("[--once] JOB_LIST", "Monitor and potentially resubmit Slurm jobs."),
    "bader": ("", "Run Bader analysis and remove intermediate files."),
    "bk": ("PATH", "Create a tar archive and delete the original."),
    "ej": ("JOB_ID", "Open an interactive shell in a Slurm job directory."),
    "get_mag": ("", "Extract an OUTCAR magnetization block."),
    "get_ts": ("", "Print the highest-energy NEB image."),
    "liste": ("", "List energies from subdirectories or a list file."),
    "rmall": ("[light|deep] [--dry-run]", "Delete matching VASP files."),
    "save_calculations": ("[N]", "Move outputs to numbered backups and restore POSCAR."),
    "zpe": ("[OUTCAR]", "Print zero-point energy from vibrational modes."),
}

# Explicit opt-in for cleanup, job control and changes to the source tree.
CONFIRM = {"autocheck.sh", "bk.sh", "bader.sh", "rmall.sh", "save_calculations.sh", "update_incar"}


def catalog():
    commands = {}
    for name, record in ACTION_REGISTRY.items():
        commands[name] = dict(record, usage=record["usage"].removeprefix(f"python {name}.py").strip())
    for name, (args, description) in PYTHON.items():
        commands[name] = dict(script=BASE_DIR / f"{name}.py", usage=args, description=description)
    for name, (args, description) in BASH.items():
        script = ROOT / "actions_bash" / f"{name}.sh"
        commands[script.name] = dict(script=script, usage=args, description=description)
    for name, info in commands.items():
        info.update(name=name, script=str(info["script"].relative_to(ROOT)),
                    requires_confirm=name in CONFIRM)
        prefix = "q-robot run " + ("--confirm " if name in CONFIRM else "")
        info["usage"] = (prefix + name + " " + info["usage"]).rstrip()
    return dict(sorted(commands.items()))
