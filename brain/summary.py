"""Read-only, bounded VASP output evidence for local and copied calculations."""
from itertools import islice
import math
from pathlib import Path
import re

from . import outcar


def finite(token):
    value = outcar._number(token)
    if not math.isfinite(value):
        raise ValueError("non-finite value")
    return value


def spectra(path):
    """Header metadata only. Do not infer a gap or a metal from smearing."""
    with path.open(errors="replace") as stream:
        for _ in range(5):
            next(stream)
        header = next(stream).split()
    if path.name == "EIGENVAL":
        electrons, nk, nb = header[:3]
        if int(nk) < 1 or int(nb) < 1:
            raise ValueError("invalid dimensions")
        return dict(electrons=finite(electrons), kpoints=int(nk), bands=int(nb))
    high, low, n, ef = header[:4]
    if int(n) < 1 or finite(high) <= finite(low):
        raise ValueError("invalid energy grid")
    return dict(points=int(n), min_eV=finite(low), max_eV=finite(high), fermi_eV=finite(ef))


def last_forces(lines, nions):
    """Reject a truncated final block instead of substituting earlier forces."""
    indices = [i for i, line in enumerate(lines) if "TOTAL-FORCE" in line]
    if not indices:
        return None
    maximum = None
    count = 0
    for line in islice(lines, indices[-1]+1, None):
        if line.strip().startswith("----"):
            if count:
                if nions and count != nions:
                    break
                return maximum
            continue
        parts = line.split()
        if len(parts) != 6:
            break
        values = [finite(v) for v in parts]
        magnitude = math.hypot(*values[3:])
        if not math.isfinite(magnitude):
            break
        maximum = max(maximum or 0, magnitude)
        count += 1
    raise ValueError("incomplete final force block")


def diagnose(row, lines, source):
    for pattern, code, hint in (
        ("ZBRENT", "ZBRENT", "Check the last geometry and electronic convergence before restarting."),
        ("BRMIX", "BRMIX", "Review charge mixing, magnetic initialization and restart files."),
        ("EDDDAV", "EDDDAV", "Inspect close contacts and the electronic solver log."),
        ("KILLED BY SIGNAL", "signal", "Check scheduler logs for resource or time limits."),
        ("OUT OF MEMORY", "memory", "Check peak memory and scheduler limits."),
    ):
        if any(pattern in line.upper() for line in lines):
            row["diagnostics"].append(dict(code=code, source=source, hint=hint))


def inspect_outcar(path, row):
    tags = {}
    with path.open(errors="replace") as stream:
        for line in islice(stream, 4000):
            if outcar._ITERATION.search(line):
                break
            for key, value in re.findall(r"\b(NSW|NELM|IBRION|NIONS)\s*=\s*(-?\d+)\b", line):
                tags[key] = int(value)
    row["parameters"] = tags
    lines = outcar.tail_lines(path, 20000)
    if len(lines) == 20000 and not any(outcar._ITERATION.search(s) for s in lines):
        row["warnings"].append("No iteration found in the final 20000 lines")
    diagnose(row, lines, "OUTCAR")
    # Keep only the final ionic step and require fresh electronic evidence.
    last = 0
    for i, line in enumerate(lines):
        match = outcar._ITERATION.search(line)
        if match:
            ionic, electronic = map(int, match.groups())
            last = i
            row.update(ionic_step=ionic, electronic_step=electronic)
    final = lines[last:]
    row["finished"] = any("General timing and accounting" in s or "Voluntary context" in s for s in final)
    ediff = any(outcar.LOOK_ELEC_CONVERGE in s for s in final)
    accuracy = any(outcar.LOOK_CONVERGE in s for s in final)
    row.update(ediff_marker=ediff, ionic_marker=accuracy)
    for field, pattern in (("sigma0_eV", outcar._ENERGY), ("toten_eV", outcar._TOTEN)):
        for line in reversed(final):
            match = pattern.search(line)
            if match:
                try:
                    row[field] = finite(match.group(1))
                except ValueError:
                    row["warnings"].append("Invalid " + field)
                break
    try:
        row["max_force_eV_A"] = last_forces(final, tags.get("NIONS"))
    except ValueError as error:
        row["warnings"].append(str(error))
    relaxation = tags.get("IBRION") in (1, 2, 3) and tags.get("NSW", 0) > 0
    static = tags.get("NSW") == 0 or tags.get("IBRION") == -1
    hit_nelm = 0 < tags.get("NELM", 0) <= (row["electronic_step"] or 0)
    hit_nsw = relaxation and row["ionic_step"] is not None and row["ionic_step"] >= tags["NSW"]
    if row["finished"] and hit_nelm and not ediff:
        row["diagnostics"].append(dict(code="NELM", source="OUTCAR",
            hint="Electronic step limit reached. Inspect the final SCF residuals and mixing history."))
    if row["finished"] and hit_nsw and not accuracy:
        row["diagnostics"].append(dict(code="NSW", source="OUTCAR",
            hint="Check remaining forces and constraints before considering more ionic steps."))
    if not row["finished"]:
        row["status"] = "incomplete"
    elif (hit_nelm and not ediff) or (hit_nsw and not accuracy):
        row["status"] = "limit_reached"
    elif ediff and (static or (relaxation and accuracy)) and row["ionic_step"] is not None:
        row["status"] = "converged"
    else:
        row["status"] = "unconfirmed"


def summarize(directory, structures=False):
    folder = Path(directory).expanduser().absolute()
    row = dict(directory=str(folder), status="missing", finished=None, parameters={},
               ediff_marker=None, ionic_marker=None, ionic_step=None, electronic_step=None,
               sigma0_eV=None, toten_eV=None, max_force_eV_A=None, eigenval=None, doscar=None,
               diagnostics=[], warnings=[])
    if not folder.is_dir():
        row.update(status="error", warnings=["Directory not accessible"])
        return row
    try:
        if (folder/"OUTCAR").is_file():
            inspect_outcar(folder/"OUTCAR", row)
        if (folder/"vasp.log").is_file():
            diagnose(row, outcar.tail_lines(folder/"vasp.log", 200), "vasp.log")
    except (OSError, ValueError) as error:
        row["status"] = "error"
        row["warnings"].append(str(error))
    for name in ("EIGENVAL", "DOSCAR"):
        path = folder/name
        if path.is_file():
            try:
                row[name.lower()] = spectra(path)
            except (ValueError, OSError, StopIteration):
                row["warnings"].append("Unreadable or invalid " + name + " header")
    if structures:
        for name in ("CONTCAR", "POSCAR"):
            path = folder/name
            if path.is_file() and not path.is_symlink():
                try:
                    with path.open("rb") as handle:
                        raw = handle.read(1024*1024+1)
                    if len(raw) > 1024*1024:
                        raise ValueError("larger than 1 MiB")
                    if raw.strip():
                        row["structure"] = dict(name=name, text=raw.decode())
                        break
                except (OSError, ValueError) as error:
                    row["warnings"].append(f"{name}: {error}")
    return row
