"""
Shared command definitions for Python and Bash actions.

This module exposes metadata (description, usage, dependencies, required files) and
allows other tools to discover which scripts rely on which brain APIs.
"""

from __future__ import annotations

from pathlib import Path
from typing import Dict, List, TypedDict

BASE_DIR = Path(__file__).resolve().parent


class ActionInfo(TypedDict, total=False):
    script: Path
    description: str
    usage: str
    category: str
    dependencies: List[str]
    brain_helpers: List[str]
    required_inputs: List[str]
    outputs: List[str]
    notes: str
    group: str
    replacement: str


_DETAILS: Dict[str, ActionInfo] = {
    "delete_atoms": {
        "description": "Remove atoms from a POSCAR by element symbol or 0-based index.",
        "usage": "python delete_atoms.py POSCAR C H 0 2 5",
        "category": "POSCAR editing",
        "dependencies": ["ase"],
        "brain_helpers": ["brain.poscar.parse_atom_targets"],
        "required_inputs": ["POSCAR"],
        "outputs": ["POSCAR_deleted", "atom_deleted"],
        "notes": "Uses ASE to read/write VASP structures.",
    },
    "fix_atoms": {
        "description": "Set selective-dynamics flags by indices, elements, bottom layers, or z cutoff.",
        "usage": "python fix_atoms.py -i POSCAR --layers 2 --flags FFF",
        "category": "POSCAR editing",
        "dependencies": ["ase", "numpy"],
        "brain_helpers": [],
        "required_inputs": ["POSCAR or CONTCAR"],
        "outputs": ["<input>_fixed"],
        "notes": "Indices are 0-based; existing flags of unselected atoms are kept.",
    },
    "bottom": {
        "description": "Move the lowest atom to a target z and reset c to z_max + vacuum.",
        "usage": "python bottom.py -i POSCAR --z-offset 0.1 --set-c-vacuum 15",
        "category": "POSCAR editing",
        "dependencies": ["ase", "numpy"],
        "brain_helpers": [],
        "required_inputs": ["POSCAR"],
        "outputs": ["POSCAR_bottomed.vasp"],
        "notes": "Requires the c vector to lie along Cartesian z.",
    },
    "get_mag": {
        "description": "Extract per-atom magnetizations from OUTCAR and map them to POSCAR indices.",
        "usage": "python get_mag.py [targets...]",
        "category": "Analysis",
        "dependencies": ["ase"],
        "brain_helpers": ["brain.poscar.parse_atom_targets", "brain.outcar.get_total_magnetization"],
        "required_inputs": ["OUTCAR", "POSCAR or CONTCAR"],
        "outputs": ["Magnetization.csv"],
        "notes": "Reports the OUTCAR 'tot' column; targets default to all atoms.",
    },
    "update_incar": {
        "description": "Scan a magnetization database, export per-folder CSVs, and refresh brain/incar.py.",
        "usage": "python update_incar.py /path/to/database",
        "category": "Analysis",
        "dependencies": ["ase"],
        "brain_helpers": ["brain.outcar.get_total_magnetization"],
        "required_inputs": ["OUTCAR", "POSCAR or CONTCAR"],
        "outputs": ["Magnetization.csv", "brain/incar.py"],
        "notes": "Builds the database-derived MAGMOM dictionary used by brain.incar and the GUI.",
    },
    "zpe": {
        "description": "Zero-point energy, optional Helmholtz correction, and imaginary modes.",
        "usage": "python zpe.py -i OUTCAR [--temperature 298.15] [--show-imag]",
        "category": "Thermochemistry",
        "dependencies": ["ase (only with --temperature)"],
        "brain_helpers": ["brain.outcar.get_vibrational_modes"],
        "required_inputs": ["frequency OUTCAR"],
        "outputs": ["stdout"],
        "notes": "Uses one complete mode block: NWRITE=3 repeats counted once, degenerate modes kept.",
    },
    "get_GS_species": {
        "description": "E_DFT, ZPE, TS and G for every *_gas / adsorbate directory under a root.",
        "usage": "python get_GS_species.py --root . --output GS_species.csv",
        "category": "Thermochemistry",
        "dependencies": ["ase", "scipy"],
        "brain_helpers": ["brain.outcar.get_energy", "brain.outcar.get_vibrational_modes"],
        "required_inputs": ["OUTCAR", "OUTCAR_freq or freq/OUTCAR", "CONTCAR or POSCAR"],
        "outputs": ["GS_species.csv"],
        "notes": "298.15 K and 1 atm; gas geometry/symmetry from GAS_PROPERTIES.",
    },
    "get_bader": {
        "description": "Compute Bader charges and optionally print details for selected atoms.",
        "usage": "python get_bader.py [targets...]",
        "category": "Analysis",
        "dependencies": ["ase"],
        "brain_helpers": ["brain.poscar.parse_atom_targets"],
        "required_inputs": ["ACF.dat", "POTCAR", "POSCAR"],
        "outputs": ["bader_all.csv"],
        "notes": "Selection targets use the same helper that maps elements/indices to 0-based lists.",
    },
    "pp": {
        "description": "Concatenate POTCAR files based on POSCAR or a user-provided element list.",
        "usage": "python pp.py [element1 element2 ...]",
        "category": "POTCAR management",
        "dependencies": [],
        "brain_helpers": ["brain.potcar.concatenate", "brain.potcar.read_potcar"],
        "required_inputs": ["POSCAR (optional)", "POTCAR library under books/"],
        "outputs": ["POTCAR"],
        "notes": "If no elements are passed, it tries to infer the order from POSCAR.",
    },
}


# Short invocation patterns complement the detailed records above.
PYTHON = {
    "bm": ("DATA", "Fit a Birch-Murnaghan equation of state."),
    "cart2dire": ("[-i POSCAR] [-o FILE]", "Write Direct coordinates."),
    "cell_convert": ("[-i POSCAR] [--mode ab-plane|diagonal]", "Normalize cell orientation."),
    "center_atoms": ("FILE [--in-place]", "Center and wrap into FILE_centered. --in-place overwrites the source."),
    "check_converge": ("DIR [--skip-slurm] [--automation]", "Check VASP convergence and record status. Automation codes 10/11/12 mean scratch/rerun/completed."),
    "contcar2mol": ("FILE", "Convert a structure to a molecular representation."),
    "cssm": ("[METAL ...]", "Build metal slab structures."),
    "dcenter": ("FILE [START END]", "Calculate a band center from DOS data."),
    "dire2cart": ("[-i FILE]", "Overwrite with Cartesian coordinates and replace flags after saving a backup."),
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
    "get_incar": ("--list | --defaults | TASK ...", "List tasks or generate INCAR. No arguments launch the GUI."),
    "get_mag_ase": ("[-f OUTCAR] [-i INDEX]", "Read magnetization at an ionic step with ASE (0-based atom indices)."),
    "get_mass_center": ("[POSCAR]", "Calculate the center of mass and dipole settings."),
    "get_metal_bulk": ("METAL fcc|bcc|hcp --a A [--c C]", "Write a metal bulk structure to POSCAR."),
    "get_slab": ("METAL", "Write a metal slab to POSCAR."),
    "get_species_entropy": ("[--temperature K]", "Calculate species thermochemistry."),
    "get_top_sites": ("[CALC_DIR]", "Write GA_dict.txt and GA_matrix.csv for adsorption sites, filtering N and H."),
    "get_z": ("", "Print z extrema and cell height from CONTCAR or POSCAR."),
    "hseband": ("", "Extract HSE band energies."),
    "hsekpoints": ("", "Write HSE KPOINTS."),
    "in": ("[TASK ...]", "Generate INCAR via the compatibility entrypoint."),
    "job_path": ("JOB_ID", "Look up a Slurm working directory."),
    "kp": ("[NX NY NZ]", "Generate KPOINTS."),
    "linear_fit": ("FILE.csv", "Fit a linear model to CSV columns."),
    "md": ("A B", "Extract atom trajectories from vasprun.xml."),
    "mlab_merge": ("FILE ... [--output FILE]", "Merge ML_AB datasets."),
    "model_sim": ("--input FILE [--nperlayer N]", "Generate N adsorption candidates on four-layer bimetallic (111) slabs. Writes calculation folders."),
    "mol2poscar": ("FILE.mol [--slab FILE]", "Build a VASP structure from a molecule and slab."),
    "move_atoms": ("FROM TO SELECTION ...", "Transfer atom positions between files."),
    "ncore": ("[N]", "Update NCORE in INCAR."),
    "pbeband": ("", "Extract PBE band energies."),
    "pbekpoints": ("", "Generate PBE band path points."),
    "plot_dft": ("--type linear|neb [-i FILE] [--x-column X --y-column Y] [--name NAME] [--dirs LIST] [-o FILE]", "Plot a linear fit or NEB profile."),
    "plot_lienar": ("[-i FILE.csv]", "Plot a linear fit from CSV data."),
    "plot_neb": ("[NAME] [--dirs LIST]", "Plot an NEB energy profile."),
    "reformat": ("FILE [c|d]", "Write Cartesian or Direct coordinates without velocities."),
    "ring_count": ("[STRUCTURE] [-o FILE]", "Count hexagonal rings."),
    "rotate": ("A B TARGET ... DEGREES", "Rotate Cartesian POSCAR atoms about an axis."),
    "sort_atoms": ("[FILE] [ELEMENT ...]", "Reorder atoms by element."),
    "swap_atoms": ("within A B [-i FILE]", "Swap positions within or between structures."),
    "switch_atoms": ("A B", "Exchange chemical identities by index, keeping positions fixed."),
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
    "bader": ("[--cleanup]", "Run Bader analysis. Optional cleanup removes CHGCAR_sum."),
    "bk": ("PATH", "Create a tar archive, retaining the original."),
    "ej": ("JOB_ID", "Open an interactive shell in a Slurm job directory."),
    "get_mag": ("INDEX ... | all", "Print magnetization rows (1-based) or the full OUTCAR block."),
    "get_ts": ("", "Print the highest-energy NEB image."),
    "liste": ("", "List energies from subdirectories or a list file."),
    "rmall": ("[light|deep] [--dry-run]", "Delete matching VASP files."),
    "save_calculations": ("[N]", "Move outputs to numbered backups and restore POSCAR."),
    "zpe": ("[OUTCAR]", "Print zero-point energy from vibrational modes."),
}

# Explicit opt-in for cleanup, job control and changes to the source tree.
CONFIRM = {"autocheck.sh", "bk.sh", "bader.sh", "rmall.sh", "save_calculations.sh", "update_incar"}


GROUPS = {
    "structure": (
        "bottom cart2dire cell_convert center_atoms contcar2mol cssm delete_atoms dire2cart "
        "expand fix_atoms frequency_correction get_dimer get_metal_bulk get_slab mol2poscar "
        "move_atoms reformat rotate sort_atoms swap_atoms switch_atoms switch_layers "
        "translate xyz2mol xyz2poscar"
    ).split(),
    "inputs": (
        "get_incar hsekpoints kp mlab_merge ncore pbekpoints pp update_incar xml2mlab xps"
    ).split(),
    "analysis": (
        "bm dcenter dos_extract get_abc get_bader get_bandgap get_dis_AB get_mag get_mag_ase "
        "get_mass_center get_z hseband linear_fit md pbeband ring_count vtotav bader.sh "
        "get_mag.sh get_ts.sh liste.sh"
    ).split(),
    "thermochemistry": (
        "entropy get_GS get_GS_species get_entropy get_species_entropy zpe zpe.sh"
    ).split(),
    "visualization": (
        "plot_dft wf_plot"
    ).split(),
    "jobs": (
        "check_converge job_path autocheck.sh bk.sh ej.sh rmall.sh save_calculations.sh"
    ).split(),
    "extensions": (
        "get_gas_N2 get_top_sites get_G_NxHy model_sim"
    ).split(),
    "compatibility": (
        "in plot_lienar plot_neb wrap_atoms"
    ).split(),
}


REPLACEMENTS = {
    "in": "get_incar --defaults",
    "plot_lienar": "plot_dft --type linear",
    "plot_neb": "plot_dft --type neb",
    "wrap_atoms": "center_atoms --in-place",
}


def _build_registry() -> Dict[str, ActionInfo]:
    entries = {name: info.copy() for name, info in _DETAILS.items()}
    for specs, suffix in ((PYTHON, ".py"), (BASH, ".sh")):
        for stem, (args, description) in specs.items():
            name = stem if suffix == ".py" else stem + suffix
            entries[name] = ActionInfo(description=description, usage=args)
    for group, names in GROUPS.items():
        folder = BASE_DIR.parent / "actions" / group
        if group == "extensions":
            folder = BASE_DIR.parent / "extensions"
        elif group == "compatibility":
            folder = BASE_DIR
        for name in names:
            info = entries[name]
            info["group"] = group
            info["script"] = folder / (name if name.endswith(".sh") else name + ".py")
            if name in REPLACEMENTS:
                info["replacement"] = REPLACEMENTS[name]
    if any("group" not in record for record in entries.values()):
        raise ValueError("Every action must belong to a group")
    return entries


ACTION_REGISTRY = _build_registry()


def list_actions() -> List[str]:
    """Return all action identifiers, including extensions and compatibility names."""

    return sorted(ACTION_REGISTRY.keys())


def find_actions_by_helper(helper: str) -> List[str]:
    """List actions that declare a dependency on a specific brain helper."""

    return sorted(
        action for action, info in ACTION_REGISTRY.items() if helper in info.get("brain_helpers", [])
    )


def get_action_info(action_id: str) -> ActionInfo | None:
    """Retrieve metadata for a given action identifier."""

    return ACTION_REGISTRY.get(action_id)


__all__ = ["ActionInfo", "ACTION_REGISTRY", "list_actions", "find_actions_by_helper", "get_action_info"]
