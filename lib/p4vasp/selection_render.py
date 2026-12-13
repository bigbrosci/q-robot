"""Atom picking and selection marks for the Cairo structure views (no GTK).

Shared by the 1.x GTK3 StructureView and the V2 GTK4 view (moved out of
gtk3/structure_view.py on 2026-12-13). The host is a ModeRenderer that keeps
``self.selected`` (a p4vasp.Selection.Selection), ``self.marked_images`` and
``self.box`` and implements ``set_selection(atoms)``.
"""
import math


class SelectionRenderer:
    def toggle(self, indices, images=None):
        """Toggle atoms; images maps an atom to the periodic copy (offset key) that was picked."""
        current = list(self.selected)
        for i in dict.fromkeys(indices):
            atom = (i, 0, 0, 0)
            if atom in current:
                current.remove(atom); self.marked_images.pop(i, None)
            else:
                current.append(atom)
                if images and i in images: self.marked_images[i] = images[i]
        self.set_selection(current)

    @staticmethod
    def offset_key(offset):
        return tuple(round(v, 4) for v in offset)

    def circled_images(self, chosen):
        """Display positions to circle: the picked copy of each selected atom, else its home copy."""
        home = {}
        for n, (i, offset) in enumerate(zip(self.indices, self.offsets)):
            if i in chosen and i not in self.marked_images:
                size = sum(v*v for v in offset)
                if i not in home or size < home[i][0]: home[i] = (size, n)
        wanted = {n for _, n in home.values()}
        for n, (i, offset) in enumerate(zip(self.indices, self.offsets)):
            if i in chosen and self.marked_images.get(i) == self.offset_key(offset): wanted.add(n)
        picked = {self.indices[n] for n in wanted}
        for i in chosen-picked:  # picked copy no longer displayed (fewer repeats): fall back to the nearest one
            candidates = [(sum(v*v for v in offset), n) for n, (j, offset) in enumerate(zip(self.indices, self.offsets)) if j == i]
            if candidates: wanted.add(min(candidates)[1])
        return wanted

    def atom_at(self, px, py):
        """(atom index, offset key) of the frontmost visible sphere under (px, py), or None."""
        hits = []
        for n, p in enumerate(self.display_positions()):
            x, y, z = self.project(p); i = self.indices[n]
            radius = self.atom_screen_radius(i, z)
            if i not in self.hidden and (px-x)**2+(py-y)**2 <= radius**2: hits.append((z, n))
        if not hits:
            return None
        n = max(hits)[1]
        return self.indices[n], self.offset_key(self.offsets[n])

    def atoms_in_box(self, x0, y0, x1, y1, w, h):
        """Atoms (and the picked copies) whose projected centres lie in the rectangle."""
        left, right = sorted((x0, x1)); top, bottom = sorted((y0, y1))
        picked = []; images = {}
        for i, offset, point in zip(self.indices, self.offsets, self.display_positions()):
            x, y, z = self.project(point)
            if i not in self.hidden and 0 <= x <= w and 0 <= y <= h and left <= x <= right and top <= y <= bottom:
                picked.append(i); images.setdefault(i, self.offset_key(offset))
        return picked, images

    def draw_selection(self, cr):
        """Accent rings around selected atoms and the dashed Shift-drag box."""
        from p4vasp.viewer_theme import palette
        chosen = set(self.selected.getAtoms())
        circled = self.circled_images(chosen)
        accent = palette()['accent']
        for n, (i, p) in enumerate(zip(self.indices, self.display_positions())):
            if n in circled and i not in self.hidden:
                x, y, z = self.project(p)
                radius = self.atom_screen_radius(i, z)+3
                # Soft halo, then a crisp accent ring.
                cr.new_path(); cr.arc(x, y, radius+1.5, 0, 2*math.pi)
                cr.set_source_rgba(*accent, .28); cr.set_line_width(6.); cr.stroke()
                cr.new_path(); cr.arc(x, y, radius, 0, 2*math.pi)
                cr.set_source_rgb(*accent); cr.set_line_width(2.); cr.stroke()
        cr.set_source_rgb(*accent); cr.set_line_width(2.)
        if self.box is not None:
            x, y, x1, y1, w, h = self.box
            if (w, h) == (self.get_allocated_width(), self.get_allocated_height()):
                cr.new_path(); cr.rectangle(x, y, x1-x, y1-y)
                cr.set_source_rgba(*accent, .12); cr.fill_preserve()
                cr.set_source_rgb(*accent); cr.set_dash([5., 3.]); cr.stroke(); cr.set_dash([])


def selection_summary(symbols, atoms):
    """'Cu: 0, 1 | O: 5' — zero-based indices grouped by element, as in the 1.x footer."""
    groups = {}
    for i in sorted(set(atoms)):
        if 0 <= i < len(symbols):
            groups.setdefault(symbols[i], []).append(str(i))
    return ' | '.join('%s: %s' % (symbol, ', '.join(indices)) for symbol, indices in groups.items())
