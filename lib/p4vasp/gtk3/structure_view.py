"""Editable startup canvas; frequency ModeView remains display-only."""
import math
from dataclasses import dataclass
from p4vasp.Structure import physical_geometry
from p4vasp.gtk3 import Gtk,Gdk
from p4vasp.gtk3.mode_view import ModeView, _multiply, _show_rotation
from p4vasp.mode_render import structure_data  # noqa: F401  (re-exported)
from p4vasp.Selection import selection


@dataclass
class AtomDrag:
    data: dict
    atoms: frozenset
    x: float
    y: float
    scale: float
    rotation: tuple
    displacement: tuple = (0., 0., 0.)


class StructureView(ModeView):
    def __init__(self,owner,*,editable=True,selected=None):
        self.owner=owner;self.pointer=None;self.box=None
        self.atom_drag = None
        self.editable=editable
        self.selected=selection() if selected is None else selected
        self.marked_images={}  # atom index -> offset key of the copy the user picked
        self.welcome=None  # callable(view, cr) drawn while there is no structure
        super().__init__()
        from p4vasp.viewer_style import structure_radius_factor
        self.radius_factor=structure_radius_factor()
        self.default_zoom=2.
        self.set_can_focus(True)
        self.add_events(Gdk.EventMask.ENTER_NOTIFY_MASK|Gdk.EventMask.LEAVE_NOTIFY_MASK|Gdk.EventMask.KEY_PRESS_MASK)
        self.connect('enter-notify-event',self.enter)
        self.connect('leave-notify-event',self.leave)
        self.connect('key-press-event',self.key)
        self.connect('focus-out-event',self.cancel_drag)
        self.connect('unmap',self.cancel_drag)

    def rotate_about_mass_center(self, axis, degrees=15.):
        if not self.data or not self.indices:
            return
        masses = [self.data['masses'][index] for index in self.indices]
        if any(mass is None for mass in masses):
            raise ValueError('Center of mass requires a known mass for every atom.')
        total = math.fsum(masses)
        points = self.display_positions()
        pivot = [math.fsum(mass / total * point[coordinate] for mass, point in zip(masses, points))
                 for coordinate in range(3)]
        x, y, _ = self.project(pivot)
        angles = [0., 0., 0.]
        angles[axis] = math.radians(degrees)
        self.rotation = _multiply(self.rotation, _show_rotation(*angles))
        new_x, new_y, _ = self.project(pivot)
        self.pan = (self.pan[0] + x - new_x, self.pan[1] + new_y - y, self.pan[2])
        self.drag = None
        self.queue_draw()

    def enter(self,widget,event):
        self.grab_focus();self.pointer=(event.x,event.y);return False

    def leave(self,*_):
        self.pointer=None;return False

    def toggle(self,indices,images=None):
        """Toggle atoms; images maps an atom to the periodic copy (offset key) that was picked."""
        current=list(self.selected)
        for i in dict.fromkeys(indices):
            atom=(i,0,0,0)
            if atom in current:
                current.remove(atom);self.marked_images.pop(i,None)
            else:
                current.append(atom)
                if images and i in images:self.marked_images[i]=images[i]
        self.set_selection(current)

    @staticmethod
    def offset_key(offset):
        return tuple(round(v,4) for v in offset)

    def circled_images(self,chosen):
        """Display positions to circle: the picked copy of each selected atom, else its home copy."""
        home={}
        for n,(i,offset) in enumerate(zip(self.indices,self.offsets)):
            if i in chosen and i not in self.marked_images:
                size=sum(v*v for v in offset)
                if i not in home or size<home[i][0]:home[i]=(size,n)
        wanted={n for _,n in home.values()}
        for n,(i,offset) in enumerate(zip(self.indices,self.offsets)):
            if i in chosen and self.marked_images.get(i)==self.offset_key(offset):wanted.add(n)
        picked={self.indices[n] for n in wanted}
        for i in chosen-picked:  # picked copy no longer displayed (fewer repeats): fall back to the nearest one
            candidates=[(sum(v*v for v in offset),n) for n,(j,offset) in enumerate(zip(self.indices,self.offsets)) if j==i]
            if candidates:wanted.add(min(candidates)[1])
        return wanted

    def set_data(self, data):
        self.marked_images = {}
        super().set_data(data)

    def set_selection(self, atoms):
        kept = {atom[0] if isinstance(atom, (tuple, list)) else atom for atom in atoms}  # (i,nx,ny,nz) or i
        self.marked_images = {i: key for i, key in self.marked_images.items() if i in kept}
        self.selected.setSelection(atoms)
        self.selected.notify(self.owner)
        self.owner.notifyAtomSelection(self.selected,self.owner)

    def press(self,widget,event):
        self.grab_focus();self.pointer=(event.x,event.y)
        if self.atom_drag is not None:
            return True
        if self.data and event.button==1 and event.state&Gdk.ModifierType.SHIFT_MASK:
            self.box=[event.x,event.y,event.x,event.y,self.get_allocated_width(),self.get_allocated_height()]
            self.queue_draw();return True
        if self.data and self.editable and event.button == 1 and event.state & Gdk.ModifierType.CONTROL_MASK:
            atoms = frozenset(self.selected.getAtoms()).intersection(range(len(self.positions)))
            if atoms and self.owner.editable_source() is not None:
                candidates = (self.project(point) for i, point in zip(self.indices, self.display_positions())
                              if i in atoms and i not in self.hidden)
                anchor = min(candidates, key=lambda p: (p[0]-event.x)**2 + (p[1]-event.y)**2, default=None)
                scale = self.projection_scale() * (self.depth_scale(anchor[2]) if anchor else 1.)
                self.atom_drag = AtomDrag(self.data, atoms, event.x, event.y, scale, self.rotation)
                self.drag = None
                return True
        return super().press(widget,event)

    def motion(self,widget,event):
        self.pointer=(event.x,event.y)
        if self.atom_drag is not None:
            drag = self.atom_drag
            dx, dy = (event.x-drag.x)/drag.scale, (drag.y-event.y)/drag.scale
            drag.displacement = tuple(dx*right + dy*up for right, up in zip(*drag.rotation[:2]))
            self.queue_draw()
            return True
        if self.box is not None:
            self.box[2:4]=[event.x,event.y];self.queue_draw();return True
        return super().motion(widget,event)

    def release(self,widget,event):
        if self.atom_drag is not None and event.button == 1:
            self.motion(widget,event)
            drag = self.atom_drag
            self.atom_drag = None
            if drag.data is self.data and drag.atoms == set(self.selected.getAtoms()) and any(drag.displacement):
                self.owner.edit('translate', drag.displacement)
            self.queue_draw()
            return True
        if self.box is not None and event.button==1:
            self.box[2:4]=[event.x,event.y]
            x0,y0,x1,y1,w,h=self.box;self.box=None
            if self.data and (w,h)==(self.get_allocated_width(),self.get_allocated_height()) and abs(x1-x0)>=3 and abs(y1-y0)>=3:
                left,right=sorted((x0,x1));top,bottom=sorted((y0,y1))
                picked=[];images={}
                for i,offset,point in zip(self.indices,self.offsets,self.display_positions()):
                    x,y,z=self.project(point)
                    if i not in self.hidden and 0<=x<=w and 0<=y<=h and left<=x<=right and top<=y<=bottom:
                        picked.append(i);images.setdefault(i,self.offset_key(offset))
                self.toggle(picked,images)
            self.queue_draw();return True
        return super().release(widget,event)

    def cancel_drag(self,*args):
        self.atom_drag = None
        self.box=None
        self.queue_draw()
        return super().cancel_drag(*args)

    def key(self,widget,event):
        if self.atom_drag is not None:
            if event.keyval == Gdk.KEY_Escape:
                self.cancel_drag()
            return True
        if event.state&(Gdk.ModifierType.CONTROL_MASK|Gdk.ModifierType.MOD1_MASK|Gdk.ModifierType.META_MASK):return False
        name=Gdk.keyval_name(event.keyval)
        if name=='Escape':
            if self.box is not None:self.box=None;self.queue_draw()
            else:
                self.set_selection([])
            return True
        if self.box is not None:return True
        if not self.data:return False
        if name=='space' and self.pointer is not None:
            px,py=self.pointer;hits=[]
            for n,p in enumerate(self.display_positions()):
                x,y,z=self.project(p);i=self.indices[n]
                radius=self.atom_screen_radius(i, z)
                if i not in self.hidden and (px-x)**2+(py-y)**2<=radius**2:hits.append((z,n))
            if hits:
                n=max(hits)[1];i=self.indices[n]
                self.toggle([i],{i:self.offset_key(self.offsets[n])})
            return True
        if not self.editable:return False
        shift=bool(event.state&Gdk.ModifierType.SHIFT_MASK)
        if name=='Delete' and not shift:
            self.owner.edit('delete');return True
        if name in ('Left','Right','Up','Down'):
            horizontal=name in ('Left','Right')
            row=(1 if horizontal else 0) if shift else (0 if horizontal else 1)
            sign=-1 if name=='Left' or name==('Up' if shift else 'Down') else 1
            self.owner.edit('rotate' if shift else 'move',[sign*v for v in self.rotation[row]])
            return True
        return False

    def scroll(self, widget, event):
        if self.atom_drag is not None:
            return True
        return super().scroll(widget, event)

    def display_positions(self):
        points = super().display_positions()
        drag = self.atom_drag
        if drag is not None and drag.data is self.data:
            for index, point in zip(self.indices, points):
                if index in drag.atoms:
                    for axis, delta in enumerate(drag.displacement):
                        point[axis] += delta
        return points

    def on_draw(self,widget,cr):
        if not self.data:
            self.paint_background(cr)
            if self.welcome is not None:self.welcome(self,cr)
            return False
        super().on_draw(widget,cr)
        chosen=set(self.selected.getAtoms())
        circled=self.circled_images(chosen)
        from p4vasp.viewer_theme import palette
        accent=palette()['accent']
        for n,(i,p) in enumerate(zip(self.indices,self.display_positions())):
            if n in circled and i not in self.hidden:
                x,y,z=self.project(p)
                radius=self.atom_screen_radius(i, z)+3
                # Soft halo, then a crisp accent ring.
                cr.new_path();cr.arc(x,y,radius+1.5,0,2*math.pi)
                cr.set_source_rgba(*accent,.28);cr.set_line_width(6.);cr.stroke()
                cr.new_path();cr.arc(x,y,radius,0,2*math.pi)
                cr.set_source_rgb(*accent);cr.set_line_width(2.);cr.stroke()
        cr.set_source_rgb(*accent);cr.set_line_width(2.)
        if self.box is not None:
            x,y,x1,y1,w,h=self.box
            if (w,h)==(self.get_allocated_width(),self.get_allocated_height()):
                cr.new_path();cr.rectangle(x,y,x1-x,y1-y)
                cr.set_source_rgba(*accent,.12);cr.fill_preserve()
                cr.set_source_rgb(*accent);cr.set_dash([5.,3.]);cr.stroke();cr.set_dash([])
        return False
