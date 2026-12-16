#!/usr/bin/python3

#  p4vasp is a GUI-program and a library for processing outputs of the
#  Vienna Ab-inition Simulation Package (VASP)
#  (see http://cms.mpi.univie.ac.at/vasp/Welcome.html)
#
#  Copyright (C) 2003  Orest Dubay <odubay@users.sourceforge.net>
#
#  This program is free software; you can redistribute it and/or modify
#  it under the terms of the GNU General Public License as published by
#  the Free Software Foundation; either version 2 of the License, or
#  (at your option) any later version.
#
#  This program is distributed in the hope that it will be useful,
#  but WITHOUT ANY WARRANTY; without even the implied warranty of
#  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#  GNU General Public License for more details.
#
#   You should have received a copy of the GNU General Public License
#  along with this program; if not, write to the Free Software
#  Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA


from p4vasp import gtk3 as gtk
from p4vasp.gtk3 import gobject
from p4vasp import *
from p4vasp.graph import *
from p4vasp.store import *
from p4vasp.applet.Applet import *
import p4vasp.sellang
from p4vasp.StructureWindow import *
from p4vasp.util import getAtomtypes
from p4vasp.viewer_style import structure_sphere_size
import p4vasp.Selection
import p4vasp.applet.StructureWindowApplet

class SubtrSequence:
    def __init__(self,src,subtr,mul=1):
        self.src=src
        self.subtr=subtr
        self.mul=mul
    def __len__(self):
        return len(self.src.system.STRUCTURE_SEQUENCE_L)
    def __getitem__(self,key):
        l=[]
        s=self.src.system.STRUCTURE_SEQUENCE_L[key]
        sub=self.src.system[self.subtr].get()
        for i in range(len(s)):
            l.append(self.mul*(s[i]-sub[i]))
        return l

class StructureWindowControlApplet(Applet,p4vasp.Selection.SelectionListener):
    menupath=["Structure","Control"]
    VIEW_TOOLS = (
        ('sphere_size_tool','cell_repeat_tool','front_button',
         'bottom_button','ortho_button','persp_button',
         'home_button','zoom_in_button','zoom_out_button'),
        ('rotate_x_tool','rotate_y_tool','rotate_z_tool','zoom_11_button','cuc_button',
         'tuc_button','showcell_button','hidecell_button','bonds_button','background_button','foto_button','potcar_button'),
    )

    @classmethod
    def createViewTools(cls,owner,*,preview=False,promote=None):
        """Reuse the existing Glade icons and Control callbacks beside a model."""
        from gi.repository import GdkPixbuf
        from p4vasp.util import loadGlade
        controller=cls()
        controller.model_owner=owner
        if preview:
            controller.swin=lambda:owner.swin
        window_tools=('cuc_button','tuc_button','foto_button')

        def open_show_action(widget,handler):
            full_owner=promote()
            if full_owner is not None:
                full_controller=cls()
                full_controller.model_owner=full_owner
                getattr(full_controller,handler)(widget)

        sources=[loadGlade('swincontrol.glade',name) for name in ('toolbar1','toolbar2')]
        tools=gtk.Gtk.Box(orientation=gtk.Gtk.Orientation.VERTICAL)
        class WrappingToolbar(gtk.Gtk.Toolbar):
            def do_get_preferred_width(self):
                _, natural = gtk.Gtk.Toolbar.do_get_preferred_width(self)
                # A whole row must not impose its unwrapped width on the window.
                minimum = max((item.get_preferred_width()[0] for item in self.get_children()), default=1)
                return minimum, max(minimum, natural)

        rows=[]
        def add_row():
            row=WrappingToolbar(show_arrow=False,toolbar_style=gtk.TOOLBAR_ICONS,
                                icon_size=gtk.Gtk.IconSize.SMALL_TOOLBAR)
            row.set_no_show_all(bool(rows))
            tools.pack_start(row,False,False,0); rows.append(row)
            return row
        first=add_row();add_row();add_row()
        buttons=[]
        tools.axis_rotations = []
        rotation_style = gtk.Gtk.CssProvider()
        rotation_style.load_from_data(b'button { min-width: 18px; padding: 3px; }')
        def toggle_bonds(button):
            window = owner.swin if preview else owner._cairo_window
            visible = button.get_active()
            button.set_tooltip_text('Hide bonds' if visible else 'Show bonds')
            window.showBonds(visible)

        def rotate_axis(button, axis, degrees):
            window = owner.swin if preview else owner._cairo_window
            try:
                window.view.rotate_about_mass_center(axis, degrees)
            except ValueError as error:
                msg().status(str(error))

        def current_window():
            return owner.swin if preview else owner._cairo_window

        def add_arrow_controls(grid, popover):
            """Arrows size and type rows under Sphere size (the same settings as Control › Spheres and Arrows)."""
            arrows = gtk.Gtk.Scale.new_with_range(gtk.Gtk.Orientation.HORIZONTAL, .1, 20., .1)
            arrows.set_name('arrows_size_toolbar_scale'); arrows.set_digits(1); arrows.set_draw_value(False)
            arrows.set_size_request(150, -1); arrows.set_value(1.)
            arrows_label = gtk.Gtk.Label(label='1.0×', width_chars=4)
            kind = gtk.Gtk.ComboBoxText(); kind.set_name('arrows_type_toolbar_combo')
            grid.attach(gtk.Gtk.Label(label='Arrows size', xalign=0), 0, 1, 1, 1)
            grid.attach(arrows, 1, 1, 1, 1); grid.attach(arrows_label, 2, 1, 1, 1)
            grid.attach(gtk.Gtk.Label(label='Arrows type', xalign=0), 0, 2, 1, 1)
            grid.attach(kind, 1, 2, 2, 1)

            def resize(widget):
                arrows_label.set_text(f'{widget.get_value():.1f}×')
                current_window().setArrowsScale(widget.get_value())
            size_handler = arrows.connect('value-changed', resize)

            def sync_arrows_scale(value):
                with arrows.handler_block(size_handler):
                    arrows.set_value(value)
                arrows_label.set_text(f'{value:.1f}×')

            def choose(widget):
                value = widget.get_active_id()
                if value is not None and int(value) != getattr(owner, 'arrowstype', None):
                    owner.setArrowsType(int(value))
            kind_handler = kind.connect('changed', choose)

            def refresh(*_):
                """Offer only the arrow types the loaded calculation has (as Control does)."""
                with kind.handler_block(kind_handler):
                    kind.remove_all()
                    system = getattr(owner, 'system', None)
                    choices = [(owner.NONE_ARROWS, 'None')]
                    if system is not None:
                        if system.FORCES_SEQUENCE_L is not None: choices.append((owner.FORCES_ARROWS, 'Forces'))
                        if system.INITIAL_STRUCTURE is not None: choices.append((owner.DIFF_INITIAL_ARROWS, 'Step - Initial'))
                        if system.FINAL_STRUCTURE is not None: choices.append((owner.DIFF_FINAL_ARROWS, 'Final - Step'))
                    for value, text in choices: kind.append(str(value), text)
                    kind.set_active_id(str(getattr(owner, 'arrowstype', owner.NONE_ARROWS)))
                window = getattr(owner, '_cairo_window', None)
                if window is not None: sync_arrows_scale(window.getArrowsScale())
            popover.connect('show', refresh)
            tools.arrows_scale = arrows; tools.arrows_type = kind
            tools.sync_arrows_scale = sync_arrows_scale; tools.refresh_arrows = refresh

        def repeat_tool(name):
            """Cell replication (Control › Cell replication) as a toolbar button with a popover."""
            from p4vasp.gtk3.icons import Icon
            button = gtk.Gtk.MenuButton(relief=gtk.Gtk.ReliefStyle.NONE)
            button.set_name('cell_repeat_button'); button.add(Icon('repeat_cell', 20))
            button.set_tooltip_text('Cell replication: repeat the cell along a, b and c')
            button.get_accessible().set_name('Cell replication')
            popover = gtk.Gtk.Popover(); grid = gtk.Gtk.Grid(column_spacing=6, row_spacing=6, margin=8)
            title = gtk.Gtk.Label(xalign=0); title.set_markup('<b>Cell replication</b>')
            grid.attach(title, 0, 0, 2, 1)
            spins = []
            for index, axis in enumerate(('a (dir. 1)', 'b (dir. 2)', 'c (dir. 3)')):
                spin = gtk.Gtk.SpinButton.new_with_range(1, 10, 1); spin.set_name(f'cell_repeat_{index+1}')
                grid.attach(gtk.Gtk.Label(label=axis, xalign=0), 0, index+1, 1, 1)
                grid.attach(spin, 1, index+1, 1, 1); spins.append(spin)
            reset = gtk.Gtk.Button(label='1 × 1 × 1'); reset.set_name('cell_repeat_reset')
            reset.set_tooltip_text('Show a single cell again')
            grid.attach(reset, 0, 4, 2, 1)
            grid.show_all(); popover.add(grid); button.set_popover(popover)

            def apply(*_):
                current_window().setMultiple(*(spin.get_value_as_int() for spin in spins))
            handlers = [spin.connect('value-changed', apply) for spin in spins]

            def sync_multiple(multiple):
                for spin, handler, value in zip(spins, handlers, multiple):
                    with spin.handler_block(handler):
                        spin.set_value(value)
                button.set_tooltip_text('Cell replication %d × %d × %d: repeat the cell along a, b and c' % tuple(multiple))

            def reset_cells(*_):
                for spin, handler in zip(spins, handlers):
                    with spin.handler_block(handler): spin.set_value(1)
                apply()
            reset.connect('clicked', reset_cells)
            popover.connect('show', lambda *_: sync_multiple(current_window().getMultiple()))
            item = gtk.Gtk.ToolItem(); item.set_name(name); item.add(button)
            tools.cell_repeat_button = button; tools.cell_repeat_spins = spins
            tools.sync_multiple = sync_multiple
            return item

        for names in cls.VIEW_TOOLS:
            for name in names:
                if name == 'potcar_button':
                    item = gtk.Gtk.ToolButton(label='Generate POTCAR', icon_widget=gtk.Gtk.Label(label='POTCAR'))
                    item.set_name(name)
                    item.set_tooltip_text('Generate POTCAR beside the loaded structure using saved defaults')
                    def generate_potcar(*_):
                        from p4vasp.gtk3.potcar import generate_from_view
                        window = owner.swin if preview else owner._cairo_window
                        source_owner = window.view.owner if preview else owner
                        generate_from_view(window.view.get_toplevel(), getattr(source_owner, 'system', None))
                    item.connect('clicked', generate_potcar)
                    first.insert(item, -1); buttons.append(item)
                    continue
                if name == 'sphere_size_tool':
                    scale = gtk.Gtk.Scale.new_with_range(gtk.Gtk.Orientation.HORIZONTAL, 1., 3., .1)
                    scale.set_name('sphere_size_toolbar_scale')
                    scale.set_digits(1)
                    scale.set_draw_value(False)
                    scale.set_size_request(150, -1)
                    initial_size = structure_sphere_size()
                    scale.set_value(initial_size)
                    size_label = gtk.Gtk.Label(label=f'{initial_size:.1f}×', width_chars=4)
                    scale.set_tooltip_text('Sphere size · 1×–3×. Control offers an extended range.')
                    scale.get_accessible().set_name('Sphere size')
                    # Compact toolbar button "●"; click opens the slider, the wheel steps by 0.1 and
                    # shows the size on the button for a moment.
                    sphere_button = gtk.Gtk.MenuButton(relief=gtk.Gtk.ReliefStyle.NONE)
                    sphere_button.set_name('sphere_size_button')
                    button_label = gtk.Gtk.Label(label='●')
                    sphere_button.add(button_label)
                    sphere_button.get_accessible().set_name('Sphere size')
                    sphere_button.add_events(gtk.Gdk.EventMask.SCROLL_MASK | gtk.Gdk.EventMask.SMOOTH_SCROLL_MASK)
                    flash = {'timer': None}

                    def hide_flash():
                        flash['timer'] = None
                        button_label.set_text('●')
                        return False

                    def show_size(multiplier, flash_button=False):
                        size_label.set_text(f'{multiplier:.1f}×')
                        sphere_button.set_tooltip_text(f'Sphere size {multiplier:.1f}× · click for the slider, or scroll here' if preview
                                                       else f'Sphere size {multiplier:.1f}× · click for sphere and arrow settings, or scroll here')
                        if flash_button:
                            button_label.set_text(f'● {multiplier:.1f}×')
                            if flash['timer']: gtk.GLib.source_remove(flash['timer'])
                            flash['timer'] = gtk.GLib.timeout_add(1200, hide_flash)

                    show_size(initial_size)
                    sphere_button.connect('destroy', lambda *_: flash['timer'] and gtk.GLib.source_remove(flash['timer']))

                    def resize_spheres(widget):
                        window = owner.swin if preview else owner._cairo_window
                        multiplier = widget.get_value()
                        window.setRadiusFactor(.5 * multiplier)
                        show_size(multiplier)

                    scale_handler = scale.connect('value-changed', resize_spheres)

                    def sync_sphere_size(multiplier):
                        with scale.handler_block(scale_handler):
                            scale.set_value(multiplier)
                        show_size(multiplier)

                    def scroll_size(widget, event, scale=scale):
                        direction = event.direction
                        if direction == gtk.Gdk.ScrollDirection.SMOOTH:
                            ok, _, dy = event.get_scroll_deltas()
                            if not ok or not dy: return False
                            step = -.1 if dy > 0 else .1
                        elif direction in (gtk.Gdk.ScrollDirection.UP, gtk.Gdk.ScrollDirection.DOWN):
                            step = .1 if direction == gtk.Gdk.ScrollDirection.UP else -.1
                        else:
                            return False
                        scale.set_value(round(scale.get_value()+step, 1))
                        show_size(scale.get_value(), flash_button=True)
                        return True

                    sphere_button.connect('scroll-event', scroll_size)
                    popover = gtk.Gtk.Popover()
                    slider = gtk.Gtk.Grid(column_spacing=6, row_spacing=6, margin=8)
                    slider.attach(gtk.Gtk.Label(label='Sphere size', xalign=0), 0, 0, 1, 1)
                    slider.attach(scale, 1, 0, 1, 1)
                    slider.attach(size_label, 2, 0, 1, 1)
                    if not preview:
                        # Spheres and arrows, as in Control (user request 2026-12-15).
                        add_arrow_controls(slider, popover)
                        sphere_button.get_accessible().set_name('Spheres and arrows')
                    slider.show_all()
                    popover.add(slider)
                    sphere_button.set_popover(popover)
                    item = gtk.Gtk.ToolItem()
                    item.set_name(name)
                    item.add(sphere_button)
                    first.insert(item, -1)
                    buttons.append(item)
                    tools.sphere_scale = scale
                    tools.sphere_button = sphere_button
                    tools.sync_sphere_size = sync_sphere_size
                    continue
                if name == 'cell_repeat_tool':
                    if preview:   # the start-screen preview shows one cell; Show and Control windows repeat it
                        continue
                    item = repeat_tool(name)
                    first.insert(item, -1); buttons.append(item)
                    continue
                if name.startswith('rotate_'):
                    axis_name = name[7]
                    axis = 'xyz'.index(axis_name)
                    label = axis_name.upper()
                    item = gtk.Gtk.ToolItem()
                    item.set_name(name)
                    pair = gtk.Gtk.Box(spacing=2, margin_start=2, margin_end=2)
                    overflow = gtk.Gtk.MenuItem(label=f'Rotate {label}')
                    submenu = gtk.Gtk.Menu()
                    overflow.set_submenu(submenu)
                    for index, (arrow, degrees) in enumerate((('−', -15), ('+', 15))):  # − X +
                        description = f'Rotate {label} by {degrees:+d}° about the center of mass'
                        button = gtk.Gtk.Button(label=arrow, relief=gtk.Gtk.ReliefStyle.NONE)
                        button.get_style_context().add_provider(
                            rotation_style, gtk.Gtk.STYLE_PROVIDER_PRIORITY_APPLICATION)
                        direction = 'forward' if degrees > 0 else 'reverse'
                        button.set_name(f'rotate_{axis_name}_{direction}_button')
                        button.set_tooltip_text(description)
                        button.get_accessible().set_name(description)
                        button.connect('clicked', rotate_axis, axis, degrees)
                        pair.pack_start(button, False, False, 0)
                        if index == 0:
                            pair.pack_start(gtk.Gtk.Label(label=label), False, False, 0)
                        menu_action = gtk.Gtk.MenuItem(label=description)
                        menu_action.connect('activate', rotate_axis, axis, degrees)
                        submenu.append(menu_action)
                    submenu.show_all()
                    item.set_proxy_menu_item(name, overflow)
                    item.add(pair)
                    tools.axis_rotations.append(item)
                    first.insert(item, -1)
                    buttons.append(item)
                    continue
                if name == 'bonds_button':
                    from p4vasp.gtk3.icons import Icon
                    item = gtk.Gtk.ToggleToolButton(label='Show bonds', icon_widget=Icon('bonds', 20))
                    item.set_name(name)
                    # Bonds are hidden by default (user request 2026-12-16).
                    item.set_tooltip_text('Show bonds')
                    item.set_active(False)
                    item.connect('toggled', toggle_bonds)
                    if preview:
                        owner.swin.showBonds(False)
                    first.insert(item, -1)
                    buttons.append(item)
                    tools.bond_toggle = item
                    continue
                needs_window=preview and name in window_tools
                if needs_window and promote is None:
                    continue
                source=next(source for source in sources if source.get_widget(name) is not None)
                item=source.get_widget(name)
                from p4vasp.gtk3.icons import TOOLBAR,replace_icon
                image=None if replace_icon(item,TOOLBAR.get(name,''),20) else item.get_icon_widget()
                pixbuf=image.get_pixbuf() if image is not None else None
                if pixbuf and max(pixbuf.get_width(),pixbuf.get_height())>22:
                    width,height=pixbuf.get_width(),pixbuf.get_height()
                    icon_scale=22/max(width,height)
                    image.set_from_pixbuf(pixbuf.scale_simple(round(width*icon_scale),round(height*icon_scale),
                                                              GdkPixbuf.InterpType.BILINEAR))
                item.get_parent().remove(item)
                first.insert(item,-1)
                buttons.append(item)
                signal=f'on_{name}_clicked'
                handler=signal+'_handler'
                if needs_window:
                    source.signal_connect(signal,lambda widget,handler=handler:open_show_action(widget,handler))
                else:
                    source.signal_connect(signal,getattr(controller,handler))

        for item in buttons:item.set_homogeneous(False)

        wrap_pending=False

        def wrap_tools():
            nonlocal wrap_pending
            wrap_pending=False
            if not tools.get_mapped():
                return False
            padding=first.get_style_context().get_padding(first.get_state_flags())
            border=first.get_style_context().get_border(first.get_state_flags())
            available=max(1,tools.get_allocated_width()-padding.left-padding.right-border.left-border.right-2)
            groups=[[]]; used=0
            for item in buttons:
                width=item.get_preferred_width()[1]
                if groups[-1] and used+width>available:
                    groups.append([]); used=0
                groups[-1].append(item); used+=width
            while len(rows)<len(groups):add_row()
            if any(row.get_children()!=(groups[i] if i<len(groups) else []) for i,row in enumerate(rows)):
                for item in buttons:item.get_parent().remove(item)
                for row,group in zip(rows,groups):
                    for item in group:row.insert(item,-1);item.show_all()
            for i,row in enumerate(rows):row.set_visible(i<len(groups))
            return False

        def schedule_wrap(*_):
            nonlocal wrap_pending
            if not wrap_pending:
                wrap_pending=True
                gtk.GLib.idle_add(wrap_tools)

        tools.connect('size-allocate',schedule_wrap)
        tools.connect('map',schedule_wrap)
        return tools

    def __init__(self):
        Applet.__init__(self)
        self.gladefile="swincontrol.glade"
        self.gladename="applet_frame"
        self.arrows_sequence=[]
        self.view_iso=None
        self.levelentry=None
        self.subtrentry=None
        self.subtr_density_fileselection=None
        self.charge_density_fileselection=None
        self.subtrchgcar=None
        self.chgcar=None
        self.play_flag=0
    def notifyAtomSelection(self, sel,origin):
        pass
##    self.atom_selection.set_text(sel.encode(self.structure))
#    sel=p4vasp.Selection.selection()
#    self.swin().removeSelectedAll()
#    for i,nx,ny,nz in sel:
#      self.swin().selectAtom(i,nx,ny,nz)

    def setSystem(self,s):
        if s is not self.system and self.play_flag:self.on_stop_clicked_handler(None)
        self.system=s
        self.updateSystem()

    def updateSystem(self,x=None):
        s=self.system
        self.createMenuItems()


    def createMenuItems(self):
        omenu = self.xml.get_widget("structuremenu")
        if omenu is None:
            return None
        menu=gtk.Menu()
        omenu.set_menu(menu)
        omenu.show()
        swa=self.getSWinApplet()
        swsystem=swa.system

        if swsystem is not None:
            I=0
            if swsystem.INITIAL_STRUCTURE is not None:
                item=gtk.MenuItem("Initial positions")
                item.connect("activate",self.on_structureitem_clicked_handler,
                swa.INITIAL_SEQUENCE)
                menu.append(item)
                item.show()
                if swa.sequencetype==swa.INITIAL_SEQUENCE:
                    omenu.set_history(I)
                I+=1
            if swsystem.FINAL_STRUCTURE is not None:
                item=gtk.MenuItem("Final positions")
                item.connect("activate",self.on_structureitem_clicked_handler,
                swa.FINAL_SEQUENCE)
                menu.append(item)
                item.show()
                if swa.sequencetype==swa.FINAL_SEQUENCE:
                    omenu.set_history(I)
                I+=1
            if swsystem.PRIMITIVE_STRUCTURE is not None:
                item=gtk.MenuItem("Primitive cell")
                item.connect("activate",self.on_structureitem_clicked_handler,
                swa.PRIMITIVE_SEQUENCE)
                menu.append(item)
                item.show()
                if swa.sequencetype==swa.PRIMITIVE_SEQUENCE:
                    omenu.set_history(I)
                I+=1
            if swsystem.STRUCTURE_SEQUENCE_L is not None:
                item=gtk.MenuItem("XDATCAR trajectory" if swsystem.PROGRAM=="XDATCAR" else "Arbitrary Sequence")
                item.connect("activate",self.on_structureitem_clicked_handler,
                swa.UNDEFINED_SEQUENCE)
                menu.append(item)
                item.show()
                if swa.sequencetype==swa.UNDEFINED_SEQUENCE:
                    omenu.set_history(I)
                I+=1
            if swsystem.RELAXATION_SEQUENCE_L is not None:
                item=gtk.MenuItem("Relaxation")
                item.connect("activate",self.on_structureitem_clicked_handler,
                swa.RELAXATION_SEQUENCE)
                menu.append(item)
                item.show()
                if swa.sequencetype==swa.RELAXATION_SEQUENCE:
                    omenu.set_history(I)
                I+=1
            if swsystem.MD_SEQUENCE_L is not None:
                item=gtk.MenuItem("Molecular Dynamics")
                item.connect("activate",self.on_structureitem_clicked_handler,
                swa.MD_SEQUENCE)
                menu.append(item)
                item.show()
                if swa.sequencetype==swa.MD_SEQUENCE:
                    omenu.set_history(I)
                I+=1
#      seq=swsystem.current("STRUCTURE_SEQUENCE_L")
#      if seq is not None:
#        for i in range(len(seq)):
#          item=gtk.MenuItem("step %3d"%(i+1))
#          item.connect("activate",self.on_structureitem_clicked_handler,i)
#          menu.append(item)
#          item.show()

        amenu = self.xml.get_widget("arrowstypemenu")
        if amenu is not None:
            menu=gtk.Menu()
            amenu.set_menu(menu)
            amenu.show()

            item=gtk.MenuItem("None")
            item.connect("activate",self.on_arrows_clicked_handler,swa.NONE_ARROWS)
            menu.append(item)
            item.show()
            I=0
            if swa.arrowstype==swa.NONE_ARROWS:
                amenu.set_history(I)
            I+=1

            if swsystem is not None:
                if swsystem.FORCES_SEQUENCE_L is not None:
                    item=gtk.MenuItem("Forces")
                    item.connect("activate",self.on_arrows_clicked_handler,swa.FORCES_ARROWS)
                    menu.append(item)
                    item.show()
                    if swa.arrowstype==swa.FORCES_ARROWS:
                        amenu.set_history(I)
                    I+=1
                if swsystem.INITIAL_STRUCTURE is not None:
                    item=gtk.MenuItem("Step - Initial")
                    item.connect("activate",self.on_arrows_clicked_handler,swa.DIFF_INITIAL_ARROWS)
                    menu.append(item)
                    item.show()
                    if swa.arrowstype==swa.DIFF_INITIAL_ARROWS:
                        amenu.set_history(I)
                    I+=1
                if swsystem.FINAL_STRUCTURE is not None:
                    item=gtk.MenuItem("Final - Step")
                    item.connect("activate",self.on_arrows_clicked_handler,swa.DIFF_FINAL_ARROWS)
                    menu.append(item)
                    item.show()
                    if swa.arrowstype==swa.DIFF_FINAL_ARROWS:
                        amenu.set_history(I)
                    I+=1
    def applet_activated(self,rep,a):
        if getattr(self,'model_owner',None) and a is not self.model_owner:
            return
        if         isinstance(a,p4vasp.applet.StructureWindowApplet.StructureWindowApplet):
            self.pin_status=a.pin_status
            self.updatePinStatusImage()
            self.createMenuItems()
            entry=self.xml.get_widget("seq_entry")
            if entry is not None:
                entry.set_text(str(a.index))
            sw=a.swin
            if sw is not None:
                i,j,k=sw.getMultiple()
                self.csadj1.set_value(float(i))
                self.csadj2.set_value(float(j))
                self.csadj3.set_value(float(k))
                self.ass_adj.set_value(float(sw.getArrowsScale()))
                self.bind_sphere_size(a)
                self.bind_display(a)
            self.xml.get_widget("dsx_entry").set_text(str(sw.dsx))
            self.xml.get_widget("dsy_entry").set_text(str(sw.dsy))
            self.xml.get_widget("dsz_entry").set_text(str(sw.dsz))
    def mdstep(self):
        return int(self.xml.get_widget("speedspin").get_text())
    def initUI(self):
        self.xml.get_widget("toolbar1").set_style(gtk.TOOLBAR_ICONS)
        self.xml.get_widget("toolbar2").set_style(gtk.TOOLBAR_ICONS)
        if getattr(self,'model_owner',None):
            # Applet and animation actions still belong to the right-hand panel.
            utility=gtk.Gtk.Toolbar(toolbar_style=gtk.TOOLBAR_ICONS,icon_size=gtk.Gtk.IconSize.SMALL_TOOLBAR)
            for name in ('pin_button','embedded_button','anim_button'):
                item=self.xml.get_widget(name)
                item.get_parent().remove(item)
                utility.insert(item,-1)
            for name in ('toolbar1','toolbar2'):
                bar=self.xml.get_widget(name)
                bar.get_parent().remove(bar)
            controls=self.xml.get_widget('vbox2')
            controls.pack_start(utility,False,False,0)
            controls.reorder_child(utility,0)
            utility.show_all()

        cs1=self.xml.get_widget("cell_scale1")
        cs2=self.xml.get_widget("cell_scale2")
        cs3=self.xml.get_widget("cell_scale3")
        # Cell replication is an integer operation: only 1, 2, ..., 10
        # are valid values.  Use named arguments so the constraint remains
        # unambiguous across GTK compatibility layers.
        self.csadj1=gtk.Adjustment(value=1.0, lower=1.0, upper=10.0,
                                   step_increment=1.0, page_increment=0.0,
                                   page_size=0.0)
        self.csadj2=gtk.Adjustment(value=1.0, lower=1.0, upper=10.0,
                                   step_increment=1.0, page_increment=0.0,
                                   page_size=0.0)
        self.csadj3=gtk.Adjustment(value=1.0, lower=1.0, upper=10.0,
                                   step_increment=1.0, page_increment=0.0,
                                   page_size=0.0)
        cs1.set_adjustment(self.csadj1)
        cs2.set_adjustment(self.csadj2)
        cs3.set_adjustment(self.csadj3)
        cs1.set_digits(0)
        cs2.set_digits(0)
        cs3.set_digits(0)
        self.csadj1_handler=self.csadj1.connect("value-changed",self.on_cell_scale_changed)
        self.csadj2_handler=self.csadj2.connect("value-changed",self.on_cell_scale_changed)
        self.csadj3_handler=self.csadj3.connect("value-changed",self.on_cell_scale_changed)

        self.default_sphere_adjustment=gtk.Adjustment(value=structure_sphere_size(), lower=0.1, upper=5.0,
                                    step_increment=0.1, page_increment=0.0,
                                    page_size=0.0)
        self.default_sphere_adjustment.connect("value-changed",self.on_sphere_size_scale_changed)
        self.levelentry=self.xml.get_widget("levelentry")
        self.subtrentry=self.xml.get_widget("subtrentry")
        self.bind_sphere_size(self.getSWinApplet())

        self.ass_adj=gtk.Adjustment(value=1.0, lower=0.1, upper=20.0,
                                    step_increment=0.1, page_increment=0.0,
                                    page_size=0.0)
        ass=self.xml.get_widget("arrows_size_scale")
        ass.set_adjustment(self.ass_adj)
        self.ass_adj_handler=self.ass_adj.connect("value-changed",self.on_arrows_size_scale_changed)
        self.bind_display(self.getSWinApplet())

#    self.atom_selection=self.xml.get_widget("atom_selection")

        self.createMenuItems()


        isomenu = self.xml.get_widget("isomenu")
        if isomenu is not None:
            menu=gtk.Menu()
            isomenu.set_menu(menu)
            isomenu.show()

            item=gtk.MenuItem("None")
            item.connect("activate",self.on_iso_clicked_handler,None)
            menu.append(item)
            item.show()

            item=gtk.MenuItem("Charge density (CHG)")
            item.connect("activate",self.on_iso_clicked_handler,"CHG")
            menu.append(item)
            item.show()

            item=gtk.MenuItem("Charge density (CHGCAR)")
            item.connect("activate",self.on_iso_clicked_handler,"CHGCAR")
            menu.append(item)
            item.show()

            item=gtk.MenuItem("ELF (ELFCAR)")
            item.connect("activate",self.on_iso_clicked_handler,"ELFCAR")
            menu.append(item)
            item.show()

            item=gtk.MenuItem("Local potential (LOCPOT)")
            item.connect("activate",self.on_iso_clicked_handler,"LOCPOT")
            menu.append(item)
            item.show()

            item=gtk.MenuItem("Partial charge (PARCHG)")
            item.connect("activate",self.on_iso_clicked_handler,"PARCHG")
            menu.append(item)
            item.show()

            item=gtk.MenuItem("Select file")
            item.connect("activate",self.on_selectisofile_handler)
            menu.append(item)
            item.show()
        applets().notify_on_activate.append(self.applet_activated)
        self.swin()
        if getattr(self,'model_owner',None):
            self.compactHostedPanel()

    def compactHostedPanel(self):
        if getattr(self,'_compact_panel',False):return
        from p4vasp.gtk3.model_panels import compact_control
        compact_control(self)
        self._compact_panel=True

    def getSWinApplet(self):
        if getattr(self,'model_owner',None):
            return self.model_owner
        return applets().getActive([p4vasp.applet.StructureWindowApplet.StructureWindowApplet,
                                    p4vasp.applet.STMWindowApplet.STMWindowApplet])

    def swin(self):
        w=self.getSWinApplet()
        if isinstance(w,p4vasp.applet.StructureWindowApplet.StructureWindowApplet):
            return w.swin
        else:
            return w

    def on_sample111_clicked_handler(self,*arg):
        self.xml.get_widget("dsx_entry").set_text("1")
        self.xml.get_widget("dsy_entry").set_text("1")
        self.xml.get_widget("dsz_entry").set_text("1")
        schedule(self.updateIsosurfaceGen())
    def on_sample222_clicked_handler(self,*arg):
        self.xml.get_widget("dsx_entry").set_text("2")
        self.xml.get_widget("dsy_entry").set_text("2")
        self.xml.get_widget("dsz_entry").set_text("2")
        schedule(self.updateIsosurfaceGen())
    def on_front_button_clicked_handler(self,*arg):
        self.swin().navigator.setFrontView()
    def on_back_button_clicked_handler(self,*arg):
        self.swin().navigator.setBackView()
    def on_left_button_clicked_handler(self,*arg):
        self.swin().navigator.setLeftView()
    def on_right_button_clicked_handler(self,*arg):
        self.swin().navigator.setRightView()
    def on_top_button_clicked_handler(self,*arg):
        sw=self.swin()
        sw.navigator.setTopView()
        sw.redraw()
    def on_side_button_clicked_handler(self,*arg):
        # The right view is the conventional side projection of the
        # structure (looking along the x direction).
        sw=self.swin()
        sw.navigator.setRightView()
        sw.redraw()
    def on_bottom_button_clicked_handler(self,*arg):
        self.swin().navigator.setBottomView()
    def on_home_button_clicked_handler(self,*arg):
        sw=self.swin()
        sw.navigator.setHome()
        if hasattr(sw,"fitToStructure"):
            sw.fitToStructure()
    def on_zoom_11_button_clicked_handler(self,*arg):
        self.swin().navigator.setZoom(1.0)
    def on_zoom_in_button_clicked_handler(self,*arg):
        self.swin().navigator.mulZoom(1.1)
    def on_zoom_out_button_clicked_handler(self,*arg):
        self.swin().navigator.mulZoom(1.0/1.1)
    def on_ortho_button_clicked_handler(self,*arg):
        self.swin().navigator.setPerspective(0)
    def on_persp_button_clicked_handler(self,*arg):
        self.swin().navigator.setPerspective(1)
    def on_cuc_button_clicked_handler(self,*arg):
        a=self.getSWinApplet()
        a.cell_centering=a.CELL_CENTERING_ZERO
        a.updateSeq()
    def on_tuc_button_clicked_handler(self,*arg):
        a=self.getSWinApplet()
        a.cell_centering=a.CELL_CENTERING_INSIDE
        a.updateSeq()
    def on_cell_scale_changed(self,*arg):
        self.swin().setMultiple(int(self.csadj1.get_value()),
                                int(self.csadj2.get_value()),
                                int(self.csadj3.get_value()))
    def bind_sphere_size(self, owner):
        window = getattr(owner, '_cairo_window', None)
        self.sss_adj = window.sphere_adjustment if window is not None else self.default_sphere_adjustment
        self.xml.get_widget('sphere_size_scale').set_adjustment(self.sss_adj)

    def bind_display(self, owner):
        """Follow cell replication and arrows size changed from the toolbar (user request 2026-12-15)."""
        window = getattr(owner, '_cairo_window', None)
        if window is not None and self.sync_from_window not in window.display_listeners:
            window.display_listeners.append(self.sync_from_window)

    def sync_from_window(self, window):
        if self.getSWinApplet() is None or getattr(self.getSWinApplet(), '_cairo_window', None) is not window:
            return
        adjustments = ((self.csadj1, self.csadj1_handler), (self.csadj2, self.csadj2_handler),
                       (self.csadj3, self.csadj3_handler))
        for (adjustment, handler), value in zip(adjustments, window.getMultiple()):
            with adjustment.handler_block(handler):
                adjustment.set_value(float(value))
        with self.ass_adj.handler_block(self.ass_adj_handler):
            self.ass_adj.set_value(float(window.getArrowsScale()))

    def on_sphere_size_scale_changed(self,*arg):
        self.swin().setRadiusFactor(0.5*self.sss_adj.get_value())
    def on_arrows_size_scale_changed(self,*arg):
        self.swin().setArrowsScale(self.ass_adj.get_value())

    def on_show_button_clicked_handler(self,*arg):
        if self.system is not None:
            a=p4vasp.Selection.selection().getAtoms()
            info=self.swin().structure_drawer.info
            l=info.len()
            for i in a:
                if i>=0 and i<l:
                    info.getRecord(i).hidden=0
            self.hidden=list(filter(lambda i,f=info.getRecord:f(i).hidden,list(range(l))))
        self.swin().updateStructure()

    def on_hide_button_clicked_handler(self,*arg):
        if self.system is not None:
            a=p4vasp.Selection.selection().getAtoms()
            info=self.swin().structure_drawer.info
            l=info.len()
            for i in a:
                if i>=0 and i<l:
                    info.getRecord(i).hidden=1
            self.hidden=list(filter(lambda i,f=info.getRecord:f(i).hidden,list(range(l))))
        self.swin().updateStructure()

    def on_showonly_button_clicked_handler(self,*arg):
        if self.system is not None:
            a=p4vasp.Selection.selection().getAtoms()
            info=self.swin().structure_drawer.info
            l=info.len()
            for i in range(l):
                info.getRecord(i).hidden=1
            for i in a:
                if i>=0 and i<l:
                    info.getRecord(i).hidden=0
            self.hidden=list(filter(lambda i,f=info.getRecord:f(i).hidden,list(range(l))))
        self.swin().updateStructure()

    def on_hideonly_button_clicked_handler(self,*arg):
        if self.system is not None:
            a=p4vasp.Selection.selection().getAtoms()
            info=self.swin().structure_drawer.info
            l=info.len()
            for i in range(l):
                info.getRecord(i).hidden=0
            for i in a:
                if i>=0 and i<l:
                    info.getRecord(i).hidden=1
            self.hidden=list(filter(lambda i,f=info.getRecord:f(i).hidden,list(range(l))))
        self.swin().updateStructure()

    def on_showcell_button_clicked_handler(self,*arg):
        self.swin().showCell(1)
    def on_hidecell_button_clicked_handler(self,*arg):
        self.swin().showCell(0)

#  def setStructure(self,s):
#    print "setStructure"

    def setSeqIndex(self,index):
        owner=self.getSWinApplet()
        switched=False
        if owner.system is not None and owner.system.PROGRAM=='XDATCAR':
            switched=owner.sequencetype!=owner.UNDEFINED_SEQUENCE
            owner.sequencetype=owner.UNDEFINED_SEQUENCE
        owner.setIndex(index)
        if switched:self.createMenuItems()
        index=self.getSWinApplet().index
        entry=self.xml.get_widget("seq_entry")
        if entry is not None:
            entry.set_text(str(index))


    def on_seq_first_clicked_handler(self,w):
        self.setSeqIndex(0)

    def on_seq_last_clicked_handler(self,w):
        self.setSeqIndex("last")

    def on_seq_back_clicked_handler(self,w):
        self.setSeqIndex(self.getSWinApplet().index-1)

    def on_play_clicked_handler(self,w):
        if getattr(self,'play_flag',0):self.on_stop_clicked_handler(w)
        owner=self.getSWinApplet()
        if owner.system is not None and owner.system.PROGRAM=='XDATCAR':
            if owner.sequencetype!=owner.UNDEFINED_SEQUENCE or owner.index>=len(owner.system.STRUCTURE_SEQUENCE_L)-1:
                self.setSeqIndex(0)
        index=self.getSWinApplet().index
        self.play_flag=1
        self.play_id=gobject.timeout_add(200,self.play_callback)

    def play_callback(self):
        index=self.getSWinApplet().index
#    print "play",index
        self.setSeqIndex(index+self.mdstep())
        if index==self.getSWinApplet().index:
            self.play_flag=0
            return False
        self.swin().win.redraw()
        return True

    def on_stop_clicked_handler(self,w):
#    print "stop"
        if self.play_flag:
            gobject.source_remove(self.play_id)
            self.play_flag=0

    def on_seq_forward_clicked_handler(self,w):
#    print "A",self.getSWinApplet(),self.getSWinApplet().index
        self.setSeqIndex(self.getSWinApplet().index+1)
#    print "B",self.getSWinApplet(),self.getSWinApplet().index

    def on_structureitem_clicked_handler(self,w,t):
        self.getSWinApplet().setSequenceType(t)

    def on_arrows_clicked_handler(self,w,t):
        self.getSWinApplet().setArrowsType(t)

    def updateIsosurface(self):
        if self.view_iso is None:
            self.swin().setChgcar(None)
        else:
            c=None
            if type(self.view_iso)==type([]):
                if len(self.view_iso[0]):
                    c=cp4vasp.Chgcar()
                    c.read(self.view_iso[0])
            elif self.system[self.view_iso] is not None:
                c=self.system[self.view_iso].get().clone()
            if c is not None:
                if self.subtrchgcar is None:
                    s=strip(self.subtrentry.get_text())
                    if len(s):
                        self.subtrchgcar=cp4vasp.Chgcar()
                        self.subtrchgcar.read(s)
                        if self.subtrchgcar is not None:
                            try:
                                c.subtractChgcar(self.subtrchgcar)
                            except:
                                self.subtrchgcar=None
                self.swin().setChgcar(None)
                try:
                    msg().message("Isosurface Level: %s"%self.levelentry.get_text())
                    l=float(self.levelentry.get_text())
                    self.swin().setIsosurfaceLevel(l)
                except:
                    pass
            self.swin().setChgcar(c)

    def updateIsosurfaceGen(self):
        sw=self.swin()
        try:
            sw.dsx=int(self.xml.get_widget("dsx_entry").get_text())
        except:
            msg().error("Invalid downsample value x")
        try:
            sw.dsy=int(self.xml.get_widget("dsy_entry").get_text())
        except:
            msg().error("Invalid downsample value x")
        try:
            sw.dsz=int(self.xml.get_widget("dsz_entry").get_text())
        except:
            msg().error("Invalid downsample value x")

        if self.view_iso is None:
            sw.setChgcar(None)
            msg().message("isosurface off")
        else:
            if type(self.view_iso)==type([]):
                s=self.view_iso[0]
                if len(s):
                    c=cp4vasp.Chgcar()
                    g=c.createReadProcess(s)
                    yield 1
                    while next(g):
                        st=g.error()
                        if st is not None:
                            msg().error(st)
                        st=g.status()
                        if s is not None:
                            msg().status(st)
                        msg().step(g.step(),g.total())
                        yield 1
                    s=g.error()
                    if s is not None:
                        msg().error(s)
                    s=g.status()
                    if s is not None:
                        msg().status(s)
                    msg().step(g.step(),g.total())
                    msg().step(0,1)
                else:
                    c=None
            else:

                msg().message("view isosurface of %s"%self.view_iso)

                if self.system[self.view_iso] is not None:
                    self.system.scheduleFirst(self.view_iso)
                    yield 1
                    c=self.system[self.view_iso].get().clone()
                    yield 1

            if c is not None:
                if self.subtrchgcar is None:
                    s=strip(self.subtrentry.get_text())
                    if len(s):
                        msg().status("Read %s for subtraction"%s)
                        self.subtrchgcar=cp4vasp.Chgcar()
                        g=self.subtrchgcar.createReadProcess(s)
                        yield 1
                        while next(g):
                            st=g.error()
                            if st is not None:
                                msg().error(st)
                            st=g.status()
                            if s is not None:
                                msg().status(st)
                            msg().step(g.step(),g.total())
                            yield 1
                        s=g.error()
                        if s is not None:
                            msg().error(s)
                        s=g.status()
                        if s is not None:
                            msg().status(s)
                        msg().step(g.step(),g.total())
                        msg().step(0,1)

                    if self.subtrchgcar is not None:
                        try:
                            msg().status("Chgcar subtraction")
                            yield 1
                            c.subtractChgcar(self.subtrchgcar)
                            yield 1
                        except:
                            self.subtrchgcar=None

                    sw.setChgcar(None)
                    try:
                        msg().message("Isosurface Level: %s"%self.levelentry.get_text())
                        l=float(self.levelentry.get_text())
                        sw.setIsosurfaceLevel(l)
                    except:
                        pass
                    msg().status("Creating isosurface")
                    yield 1
            sw.setChgcar(c)
            msg().status("OK")

    def on_iso_clicked_handler(self,w,iso):
        self.view_iso=iso
#    self.updateIsosurface()
        schedule(self.updateIsosurfaceGen())

#  def on_levelentry_changed(self,*arg):
#    print "on_levelentry_changed"

    def on_selectsubtr_clicked_handler(self,*arg):
        if self.subtr_density_fileselection is None:
            xml=p4vasp.util.loadGlade(self.gladefile,"subtr_density_fileselection")
            xml.signal_connect('hide_widget',                     self.hide_widget_handler)
            xml.signal_connect('show_widget',                     self.show_widget_handler)
            xml.signal_connect("on_subtr_density_ok_clicked",     self.on_subtr_density_ok_clicked_handler)
            xml.signal_connect("on_subtr_density_cancel_clicked", self.on_subtr_density_cancel_clicked_handler)
            self.subtr_density_fileselection=xml.get_widget("subtr_density_fileselection")
        self.subtr_density_fileselection.show()

    def on_selectisofile_handler(self,*arg):
        if self.charge_density_fileselection is None:
            xml=p4vasp.util.loadGlade(self.gladefile,"charge_density_fileselection")
            xml.signal_connect('hide_widget',                     self.hide_widget_handler)
            xml.signal_connect('show_widget',                     self.show_widget_handler)
            xml.signal_connect("on_charge_density_ok_clicked",    self.on_charge_density_ok_clicked_handler)
            xml.signal_connect("on_charge_density_cancel_clicked",self.on_charge_density_cancel_clicked_handler)
            self.charge_density_fileselection=xml.get_widget("charge_density_fileselection")
        self.charge_density_fileselection.show()

#  def on_subtrentry_changed(self,*arg):
#    print "on_subtrentry_changed"

    def on_updateisobutton_clicked_handler(self,*arg):
#    self.updateIsosurface()
        schedule(self.updateIsosurfaceGen())

    def on_minlevelbutton_clicked_handler(self,*arg):
        c=self.swin().chgcar
        if c is not None:
            self.levelentry.set_text(str(c.getMinimum()))
    #    self.updateIsosurface()
            schedule(self.updateIsosurfaceGen())

    def on_maxlevelbutton_clicked_handler(self,*arg):
        c=self.swin().chgcar
        if c is not None:
            self.levelentry.set_text(str(c.getMaximum()))
    #    self.updateIsosurface()
            schedule(self.updateIsosurfaceGen())

    def on_avglevelbutton_clicked_handler(self,*arg):
        c=self.swin().chgcar
        if c is not None:
            self.levelentry.set_text(str(c.getAverage()))
    #    self.updateIsosurface()
            schedule(self.updateIsosurfaceGen())

    def hide_widget_handler(self,widget):
        widget.hide()

    def show_widget_handler(self,widget):
        widget.show()

    def on_subtr_density_ok_clicked_handler(self,*arg):
        self.subtrentry.set_text(self.subtr_density_fileselection.get_filename())
        self.subtr_density_fileselection.hide()
        self.subtrchgcar=None
#    self.updateIsosurface()
        schedule(self.updateIsosurfaceGen())
    def on_subtr_density_cancel_clicked_handler(self,*arg):
        self.subtr_density_fileselection.hide()


    def on_charge_density_ok_clicked_handler(self,*arg):
#    self.subtrentry.set_text(self.subtr_density_fileselection.get_filename())
#    self.subtr_density_fileselection.hide()
#    self.subtrchgcar=None
#    self.updateIsosurface()
        self.view_iso=[self.charge_density_fileselection.get_filename()]
        schedule(self.updateIsosurfaceGen())
        self.charge_density_fileselection.hide()

    def on_charge_density_cancel_clicked_handler(self,*arg):
        self.charge_density_fileselection.hide()


    def on_foto_button_clicked_handler(self,*arg):
        from p4vasp.export_image import show_export_dialog
        self.image_export_dialog = show_export_dialog(self.swin)

    def save_legacy_screenshot(self,*arg):
        import os.path
        i=1
        sw=self.swin()
        while os.path.exists("p4vasp%04d.tga"%i):
            i+=1

        x=sw.win.x
        y=sw.win.y
        w=sw.win.w
        h=sw.win.h
        w1=w+(4-w%4)%4
        if w!=w1:
            sw.win.resize(x,y,w1,h)
        cp4vasp.VisCheck()
        sw.win.redraw()
        cp4vasp.VisCheck()
        cp4vasp.VisSync()
        sw.win.saveScreenshot("p4vasp%04d.tga"%i)

    def saveanim(self):
        import cp4vasp
        seq=self.system.STRUCTURE_SEQUENCE_L
        index=self.getSWinApplet().index
#    msg().status("Save picture of the initial structure")
#    yield 1
#    self.setSeqIndex(-1)
#    self.swin().win.redraw()
#    cp4vasp.VisCheck()
#    self.swin().win.saveScreenshot("p4vasp_initial.tga")
#    msg().status("Save picture of the final structure")
#    yield 1
#    self.setSeqIndex(")
#    self.swin().win.redraw()
#    cp4vasp.VisCheck()
#    self.swin().win.saveScreenshot("p4vasp_final.tga")
        sw=self.swin()
        x=sw.win.x
        y=sw.win.y
        w=sw.win.w
        h=sw.win.h
        w1=w+(4-w%4)%4
        if w!=w1:
            sw.win.resize(x,y,w1,h)
        for i in range(len(seq)):
            msg().step(i+1,len(seq))
            msg().status("Save step %d"%i)
            yield 1
            self.setSeqIndex(i)
            sw.win.redraw()
            cp4vasp.VisCheck()
            sw.win.saveScreenshot("p4vasp_step%03d.tga"%(i+1))
        self.setSeqIndex(index)
        sw.win.redraw()
        cp4vasp.VisCheck()
        msg().status("OK")
        msg().step(0,1)

    def on_anim_button_clicked_handler(self,*arg):
        schedule(self.saveanim())
    def on_background_button_clicked_handler(self, button):
        window = self.swin()
        toplevel = button.get_toplevel()
        parent = toplevel if isinstance(toplevel, gtk.Gtk.Window) else None
        dialog = gtk.Gtk.ColorChooserDialog(title='Structure background color', transient_for=parent,
                                           modal=True, destroy_with_parent=True)
        dialog.set_use_alpha(False)
        rgba = gtk.Gdk.RGBA()
        rgba.red, rgba.green, rgba.blue = window.getBackground()
        rgba.alpha = 1.
        dialog.set_rgba(rgba)

        def apply_color(chooser, response):
            if response == gtk.Gtk.ResponseType.OK:
                rgba = chooser.get_rgba()
                rgb = (rgba.red, rgba.green, rgba.blue)
                window.setBackground(*rgb)
                linear = [c / 12.92 if c <= .04045 else ((c + .055) / 1.055)**2.4 for c in rgb]
                luminance = sum(weight * channel for weight, channel in zip((.2126, .7152, .0722), linear))
                line = 1. if luminance < .179 else 0.
                window.setCellColor(line, line, line)
            chooser.destroy()

        dialog.connect('response', apply_color)
        dialog.show_all()

    def on_pin_button_clicked_handler(self,*arg):
        self.pin_status=not self.pin_status
        self.updatePinStatusImage()
        self.getSWinApplet().pin_status=self.pin_status

    def on_drawaspoints_toggled_handler(self,*arg):
        self.swin().setDrawIsosurfaceAsPoints(self.xml.get_widget("drawAsPointsButton").get_active())
        self.swin().redraw()

    def destroy(self):
        self.on_stop_clicked_handler(None)
        if self.applet_activated in applets().notify_on_activate:
            applets().notify_on_activate.remove(self.applet_activated)

#  def on_structuremenu_clicked_handler(self,*arg):
#    print "structure changed",arg

StructureWindowControlApplet.store_profile=AppletProfile(StructureWindowControlApplet,tagname="swinControl")
#StructureApplet.config_profile=AppletProfile(StructureApplet,tagname="Structure")
