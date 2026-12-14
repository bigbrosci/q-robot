"""Five committed geometry changes per open system."""
from collections import deque

from p4vasp.Selection import selection
from p4vasp.Structure import Structure


def _state(structure):
    return (
        tuple(structure.scaling), tuple(tuple(v) for v in structure.basis),
        structure.coordinates or 'Direct', structure.comment, structure.name or '',
        tuple(tuple(v) for v in structure),
        None if structure.selective is None else tuple(tuple(flags) for flags in structure.selective),
        tuple(tuple(row) for row in structure.info.atomtypes),
    )


class StructureHistory:
    def __init__(self, structure, selected=None):
        self.structure = structure
        self.selected = selection() if selected is None else selected
        self.undo = deque(maxlen=5)
        self.redo = deque(maxlen=5)
        self.recording = False

    def snapshot(self):
        return Structure(self.structure), tuple(self.selected)

    def record(self, before):
        if _state(before[0]) != _state(self.structure):
            self.undo.append(before)
            self.redo.clear()

    def restore(self, redo=False):
        source, destination = (self.redo, self.undo) if redo else (self.undo, self.redo)
        if not source:
            return False
        destination.append(self.snapshot())
        structure, selected = source.pop()
        self.structure.setStructure(structure)
        self.selected.setSelection(selected)
        return True
