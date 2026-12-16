"""Open CONTCAR, measure in the main window, and select on its embedded model."""
import os
from pathlib import Path
import sys
import tempfile
import time
from unittest.mock import patch

import cairo
from p4vasp import scheduler
from p4vasp.applet import getAppletFrame
from p4vasp.applet.MeasureApplet import MeasureApplet
from p4vasp.applet.BuilderApplet import BuilderApplet
from p4vasp.applet.StructurePreviewApplet import StructurePreviewApplet
from p4vasp.applet.StructureWindowControlApplet import StructureWindowControlApplet
from p4vasp.gtk3 import Gdk, GLib, Gtk
from p4vasp.Selection import selection

ROOT = Path(__file__).resolve().parents[1]
FIXTURE = ('Cu chain\n2\n8 0 0\n0 8 0\n0 0 8\nCu\n4\nCartesian\n'
           '2 2 2\n3 2 2\n3 3 2\n3.5 3 3\n')

def pump(until=lambda: True):
    deadline = time.monotonic() + 10
    while time.monotonic() < deadline:
        for _ in range(8):
            next(scheduler())
        for _ in range(25):
            if not Gtk.events_pending():
                break
            Gtk.main_iteration_do(False)
        if until():
            return
        time.sleep(.01)
    raise AssertionError('Timed out waiting for Measure UI')

def pick(view, atom):
    x,y,_ = view.project(view.display_positions()[atom])
    event = Gdk.Event.new(Gdk.EventType.MOTION_NOTIFY)
    event.x,event.y = x,y
    view.emit('motion-notify-event', event)
    event = Gdk.Event.new(Gdk.EventType.KEY_PRESS)
    event.keyval = Gdk.KEY_space
    view.emit('key-press-event', event)

def tool(tools, name):
    return next(item for row in tools.get_children() for item in row.get_children()
                if item.get_name()==name)

assert Gtk.init_check()[0]
with tempfile.TemporaryDirectory(prefix='measure gtk ') as name:
    path = Path(name)/'CONTCAR'
    path.write_text(FIXTURE)
    sys.argv = ['p4v.py', str(path)]
    namespace = {'__name__': 'measure_regression'}
    exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0], str(ROOT/'p4v.py'), 'exec'), namespace)
    namespace['schedule'](namespace['init']())
    pump(lambda: getAppletFrame() is not None and
         isinstance(getAppletFrame().embedded_applet, StructurePreviewApplet) and
         getAppletFrame().embedded_applet.view.data is not None)
    frame = getAppletFrame()
    window = frame.root_window
    window.resize(900,650)
    initial = frame.embedded_applet
    pump(lambda: initial.view.get_mapped() and initial.view.get_allocated_width() > 300)
    assert initial.view.zoom==2
    assert initial.view_tools.get_mapped()
    first=tool(initial.view_tools,'front_button')
    rotation=initial.view.rotation
    first.emit('clicked')
    assert initial.view.rotation!=rotation
    initial.view.rotation=rotation
    pick(initial.view, 0)
    pick(initial.view, 1)
    assert selection().getAtoms() == [0,1]
    frame.selection_entry.set_text('0 1')
    assert selection().getAtoms() == [0,1]
    frame.getMenuItem(['Structure','Measure']).activate()
    pump(lambda: isinstance(frame.embedded_applet, MeasureApplet) and
         frame.embedded_applet.model_view.get_mapped())
    measure = frame.embedded_applet
    assert measure.window is None
    assert measure.view_tools.get_mapped()
    assert measure.model_view.zoom==2
    zoom=measure.model_view.zoom
    tool(measure.view_tools,'zoom_in_button').emit('clicked')
    assert measure.model_view.zoom>zoom
    measure.model_view.zoom=zoom
    assert measure.model_view.get_toplevel() is window
    assert measure.treeview.get_toplevel() is window
    model_x,_ = measure.model_view.translate_coordinates(window,0,0)
    table_x,_ = measure.treeview.translate_coordinates(window,0,0)
    assert model_x < table_x
    assert measure.model_view.get_allocated_width() >= 200
    assert measure.treeview.get_allocated_width() >= 200
    assert selection().getAtoms() == [0,1]
    assert measure.treeview.get_model().iter_n_children(None) == 2
    assert measure.treeview.get_model()[0][0].startswith('<b>0</b>')
    assert float(measure.treeview.get_model()[1][1]) == 2
    measure.structureopt.set_active(1)
    assert measure.step == -2
    measure.dist_button.set_active(True)
    assert '2.000000' in measure.treeview.get_model()[0][2]
    pick(measure.model_view, 2)
    assert selection().getAtoms() == [0,1,2] and measure.step == -2
    pick(measure.model_view, 3)
    assert selection().getAtoms() == [0,1,2,3]
    measure.zmat_button.set_active(True)
    table = measure.treeview.get_model()
    assert float(table[2][2]) == 90 and float(table[3][3]) == 116.57  # signed IUPAC dihedral (1.0.9)
    window.check_resize()
    image = cairo.ImageSurface(cairo.FORMAT_ARGB32,window.get_allocated_width(),window.get_allocated_height())
    window.draw(cairo.Context(image))
    image.write_to_png('/tmp/p4vasp-measure-split.png')
    measure.xml.get_widget('button_close').clicked()
    pump(lambda: frame.embedded_applet is frame.model_owner)
    assert selection().getAtoms() == [0,1,2,3]
    assert path.read_text() == FIXTURE
    viewer=frame.model_owner.swin
    assert viewer.view is measure.model_view and viewer.view.editable
    assert viewer.view.background == (1., 1., 1.)
    def same_color(a, b):
        return all(abs(x-y) < 1e-8 for x, y in zip(a, b))

    def choose_background(tools, color, response, initial):
        tool(tools, 'background_button').emit('clicked')
        chooser = next(widget for widget in Gtk.Window.list_toplevels()
                       if isinstance(widget, Gtk.ColorChooserDialog) and widget.get_visible())
        current = chooser.get_rgba()
        assert same_color((current.red, current.green, current.blue), initial)
        assert chooser.get_transient_for() is window and not chooser.get_use_alpha()
        assert not chooser.get_property('show-editor')
        if response == Gtk.ResponseType.CANCEL:
            pump(lambda: chooser.get_allocated_width() > 100)
            chooser.check_resize()
            image = cairo.ImageSurface(cairo.FORMAT_ARGB32, chooser.get_allocated_width(),
                                       chooser.get_allocated_height())
            chooser.draw(cairo.Context(image))
            image.write_to_png('/tmp/p4vasp-background-picker.png')
        rgba = Gdk.RGBA()
        rgba.red, rgba.green, rgba.blue = color
        rgba.alpha = 1.
        chooser.set_rgba(rgba)
        chooser.response(response)

    dark = (.1, .15, .2)
    choose_background(viewer.view_tools, dark, Gtk.ResponseType.CANCEL, (1., 1., 1.))
    assert viewer.view.background == (1., 1., 1.)
    choose_background(viewer.view_tools, dark, Gtk.ResponseType.OK, (1., 1., 1.))
    assert same_color(viewer.view.background, dark) and viewer.view.cell_color == (1., 1., 1.)
    startup_scale = viewer.view_tools.sphere_scale
    assert startup_scale.get_value() == 2. and viewer.view.radius_factor == 1.
    startup_scale.set_value(2.)
    assert viewer.view.radius_factor == 1.
    startup_bonds = tool(viewer.view_tools, 'bonds_button')
    assert not startup_bonds.get_active() and not viewer.view.show_bonds   # hidden by default
    startup_bonds.set_active(True)
    assert viewer.view.show_bonds
    startup_bonds.set_active(False)
    assert not viewer.view.show_bonds
    tool(viewer.view_tools,'persp_button').emit('clicked')
    assert viewer.view.perspective and frame.embedded_applet is frame.model_owner
    frame.xml.get_widget('astart p4vasp.applet.StructureWindowApplet.StructureWindowApplet').emit('clicked')
    pump(lambda: frame.embedded_applet is frame.model_owner and frame.model_owner is not None)
    assert frame.model_owner.swin.view_tools.sphere_scale.get_value() == 2.
    assert frame.model_owner.swin.view.perspective
    assert same_color(frame.model_owner.swin.view.background, dark)
    choose_background(frame.model_owner.swin.view_tools, (1., 1., 1.), Gtk.ResponseType.OK, dark)
    assert frame.model_owner.swin.view.background == (1., 1., 1.)
    assert frame.model_owner.swin.view.cell_color == (0., 0., 0.)
    assert frame.model_owner.swin.view.get_toplevel() is window
    assert selection().getAtoms()==[0,1,2,3]

    def click(applet):
        frame.xml.get_widget('astart p4vasp.applet.'+applet+'.'+applet).emit('clicked')
        pump()

    tool(viewer.view_tools, 'rotate_y_tool').get_child().get_children()[0].emit('clicked')
    viewer.view.pan=(27.,-14.,0.)
    viewer.view.zoom=1.7
    selection().setSelection([0,1]);selection().notify(None)
    camera=(viewer.view.rotation,viewer.view.pan,viewer.view.zoom,viewer.view.center,viewer.view.extent)
    frame.getMenuItem(['Structure','Measure']).activate()
    pump(lambda: isinstance(frame.embedded_applet, MeasureApplet))
    measure=frame.embedded_applet
    assert measure.model_view is viewer.view and measure.view_tools is viewer.view_tools
    assert measure.step == -2 and not viewer.view.editable
    assert (viewer.view.rotation,viewer.view.pan,viewer.view.zoom,viewer.view.center,viewer.view.extent)==camera
    assert viewer.view.perspective and not viewer.view.show_bonds and viewer.view.radius_factor == 1.
    assert selection().getAtoms()==[0,1]
    assert float(measure.treeview.get_model()[1][1]) == 2.
    delete=Gdk.Event.new(Gdk.EventType.KEY_PRESS)
    delete.keyval=Gdk.KEY_Delete
    assert not viewer.view.emit('key-press-event',delete)
    selection().setSelection([0,1,2,3]);selection().notify(None)
    before_stepping = measure.model_view.rotation
    tool(measure.view_tools, 'rotate_z_tool').get_child().get_children()[-1].emit('clicked')
    assert measure.model_view.rotation != before_stepping
    measure_bonds = tool(measure.view_tools, 'bonds_button')
    measure_bonds.set_active(False)
    assert not measure.model_view.show_bonds
    measure.model_view.zoom=1.35
    rotation=measure.model_view.rotation
    click('StructureWindowApplet')
    owner=frame.model_owner
    viewer=owner.swin
    assert frame.embedded_applet is owner and viewer._legacy is None
    assert viewer.widget.get_parent() is frame.applet_box and viewer.view.get_mapped()
    assert viewer.view.rotation==rotation and viewer.view.zoom==1.35
    assert viewer.view.pan != (0.,0.,0.) and viewer.view.editable
    assert selection().getAtoms()==[0,1,2,3]
    camera=(viewer.view.rotation,viewer.view.pan,viewer.view.zoom,viewer.view.center,viewer.view.extent)
    frame.getMenuItem(['Structure','Measure']).activate()
    pump(lambda: isinstance(frame.embedded_applet, MeasureApplet))
    frame.getMenuItem(['Edit','Builder']).activate()
    pump(lambda: isinstance(frame.embedded_applet, BuilderApplet))
    assert viewer.view.get_mapped() and viewer.view.editable
    assert owner.sequencetype == owner.INITIAL_SEQUENCE
    assert (viewer.view.rotation,viewer.view.pan,viewer.view.zoom,viewer.view.center,viewer.view.extent)==camera
    assert selection().getAtoms()==[0,1,2,3]
    click('StructureWindowApplet')
    bond_toggle = tool(viewer.view_tools, 'bonds_button')
    assert not bond_toggle.get_active() and not viewer.view.show_bonds
    bond_toggle.set_active(True)
    assert bond_toggle.get_active() and viewer.view.show_bonds
    first_row,second_row=viewer.view_tools.get_children()[:2]
    removed = {'back_button', 'left_button', 'right_button', 'top_button', 'side_button'}
    assert removed.isdisjoint(item.get_name() for row in viewer.view_tools.get_children() for item in row.get_children())
    assert first_row.get_parent().get_parent() is viewer.widget

    def save_wrap_screenshot(layout):
        ready=[]
        GLib.timeout_add(100,lambda: (ready.append(True),False)[1])
        pump(lambda: bool(ready))
        window.check_resize()
        pump()
        image=cairo.ImageSurface(cairo.FORMAT_ARGB32,window.get_allocated_width(),window.get_allocated_height())
        window.draw(cairo.Context(image))
        image.write_to_png('/tmp/p4vasp-view-tools-'+layout+'.png')

    window.resize(1400,650)
    pump(lambda: first_row.get_n_items()==21 and not second_row.get_mapped()
         and tool(viewer.view_tools,'foto_button').get_mapped())
    save_wrap_screenshot('one-row')
    window.resize(720,650)
    pump(lambda: second_row.get_mapped()
         and second_row.get_allocated_height()>20
         and tool(viewer.view_tools,'foto_button').get_mapped())
    assert all(button.get_mapped() for group in viewer.view_tools.axis_rotations
               for button in group.get_child().get_children())
    save_wrap_screenshot('two-rows')
    def all_tools_fit():
        rows=viewer.view_tools.get_children()
        items=[item for row in rows for item in row.get_children()]
        return len(items)==21 and all(not row.get_show_arrow() for row in rows) and all(
            item.get_mapped() and item.translate_coordinates(item.get_parent(),0,0)[0]>=0 and
            item.translate_coordinates(item.get_parent(),0,0)[0]+item.get_allocated_width()<=item.get_parent().get_allocated_width()
            for item in items)
    pump(all_tools_fit)
    window.resize(1000,750)
    click('StructureWindowControlApplet')
    viewer.widget.get_parent().set_position(420)
    pump(lambda: len([row for row in viewer.view_tools.get_children() if row.get_mapped()])==3 and all_tools_fit())
    assert all(button.get_mapped() for group in viewer.view_tools.axis_rotations
               for button in group.get_child().get_children())
    save_wrap_screenshot('three-rows')
    viewer.widget.get_parent().set_position(250)
    pump(lambda: len([row for row in viewer.view_tools.get_children() if row.get_mapped()])>=3 and all_tools_fit())
    click('StructureWindowApplet')
    window.resize(1400,650)
    pump(lambda: first_row.get_n_items()==21 and not second_row.get_mapped())
    window.resize(900,650)
    pump()
    tool(viewer.view_tools,'front_button').emit('clicked')
    assert viewer.view.rotation!=rotation
    rotation=viewer.view.rotation
    for applet_class in (StructureWindowControlApplet,BuilderApplet):
        click(applet_class.__name__)
        sidebar=frame.embedded_applet
        assert isinstance(sidebar,applet_class)
        assert viewer.view.get_toplevel() is sidebar.panel.get_toplevel() is window
        assert viewer.view.get_mapped() and sidebar.panel.get_mapped()
        # Compact sidebars allow a wider model; its toolbar may fit one row.
        pump(lambda: viewer.view.translate_coordinates(window,0,0)[0]
             < sidebar.panel.translate_coordinates(window,0,0)[0]
             and viewer.view.get_allocated_width()>200)
        assert first_row.get_mapped()
        left,_=viewer.view.translate_coordinates(window,0,0)
        right,_=sidebar.panel.translate_coordinates(window,0,0)
        assert left < right and viewer.view.get_allocated_width()>200
        assert not [widget for widget in Gtk.Window.list_toplevels()
                    if widget is not window and widget.get_visible()]
        if isinstance(sidebar,StructureWindowControlApplet):
            scale = viewer.view_tools.sphere_scale
            sphere_button = viewer.view_tools.sphere_button
            assert sphere_button.get_mapped() and not scale.get_mapped()  # compact "● 2.0×" button
            sphere_button.set_active(True); pump(lambda: scale.get_mapped())
            assert scale.get_mapped()
            assert scale.get_adjustment().get_lower() == 1. and scale.get_adjustment().get_upper() == 3.
            scale.set_value(3.)
            assert sidebar.sss_adj.get_value() == 3. and viewer.view.radius_factor == 1.5
            sidebar.sss_adj.set_value(.5)
            assert scale.get_value() == 1. and viewer.view.radius_factor == .25
            assert any(isinstance(w, Gtk.Label) and w.get_text() == '0.5×' for w in scale.get_parent().get_children())
            sidebar.sss_adj.set_value(2.4)
            assert scale.get_value() == 2.4 and viewer.view.radius_factor == 1.2
            assert sphere_button.get_child().get_text() == '●' and '2.4×' in sphere_button.get_tooltip_text()
            up = Gdk.Event.new(Gdk.EventType.SCROLL); up.scroll.direction = Gdk.ScrollDirection.UP
            sphere_button.emit('scroll-event', up)
            assert scale.get_value() == 2.5 and sphere_button.get_child().get_text() == '● 2.5×'  # shown while scrolling
            pump(lambda: sphere_button.get_child().get_text() == '●')
            assert sphere_button.get_child().get_text() == '●'
            sphere_button.set_active(False); pump()
            # Cell replication and arrows on the toolbar, in step with Control (user request 2026-12-15).
            tools = viewer.view_tools
            assert tool(tools, 'cell_repeat_tool').get_mapped()
            spins = tools.cell_repeat_spins
            tools.cell_repeat_button.set_active(True); pump(lambda: spins[0].get_mapped())
            spins[0].set_value(2); spins[2].set_value(3)
            assert viewer.getMultiple() == (2, 1, 3), viewer.getMultiple()
            assert (sidebar.csadj1.get_value(), sidebar.csadj2.get_value(), sidebar.csadj3.get_value()) == (2, 1, 3)
            sidebar.csadj2.set_value(2)
            assert viewer.getMultiple() == (2, 2, 3) and spins[1].get_value() == 2
            assert '2 × 2 × 3' in tools.cell_repeat_button.get_tooltip_text()
            tools.cell_repeat_button.set_active(False); pump()
            shot = cairo.ImageSurface(cairo.FORMAT_ARGB32, window.get_allocated_width(), window.get_allocated_height())
            window.draw(cairo.Context(shot)); shot.write_to_png('/tmp/p4vasp-cell-repeat.png')
            next(child for child in tools.cell_repeat_button.get_popover().get_child().get_children()
                 if isinstance(child, Gtk.Button)).clicked()
            assert viewer.getMultiple() == (1, 1, 1) and sidebar.csadj1.get_value() == 1
            sphere_button.set_active(True); pump(lambda: tools.arrows_scale.get_mapped())
            names = [row[0] for row in tools.arrows_type.get_model()]
            assert names[0] == 'None' and 'Forces' not in names, names  # CONTCAR: no forces
            tools.arrows_scale.set_value(3.)
            assert viewer.getArrowsScale() == 3. and sidebar.ass_adj.get_value() == 3.
            sidebar.ass_adj.set_value(1.5)
            assert tools.arrows_scale.get_value() == 1.5
            sphere_button.set_active(False); pump()
            assert sidebar.xml.get_widget('toolbar1').get_parent() is None
            assert sidebar.xml.get_widget('toolbar2').get_parent() is None
            tool(viewer.view_tools,'bottom_button').emit('clicked')  # Bottom
            assert viewer.view.rotation!=rotation
            tool(viewer.view_tools,'persp_button').emit('clicked')  # Perspective
            assert not viewer._legacy_visible and viewer.view.perspective and first_row.get_visible()
            assert viewer.view.get_mapped() and frame.embedded_applet is sidebar
            window.check_resize()
            shot = cairo.ImageSurface(cairo.FORMAT_ARGB32, window.get_allocated_width(), window.get_allocated_height())
            window.draw(cairo.Context(shot))
            shot.write_to_png('/tmp/p4vasp-embedded-perspective.png')
            tool(viewer.view_tools,'ortho_button').emit('clicked')  # Orthographic
            assert owner.swin is viewer and viewer.view.get_visible() and not viewer.view.perspective
            rotation=viewer.view.rotation
        else:
            zoom=viewer.view.zoom
            tool(viewer.view_tools,'zoom_in_button').emit('clicked')  # Zoom in
            assert viewer.view.zoom>zoom
            assert [row[0] for row in sidebar.treeview.get_model()]==['0','1','2','3']
            structure=owner.system.INITIAL_STRUCTURE
            sidebar.edited_h(None,'0','2.5',sidebar.model,0)
            assert structure[0][0]==2.5 and viewer.view.data['positions'][0][0]==5.
            assert selection().getAtoms()==[0,1,2,3]
            assert sidebar.treeselect.count_selected_rows()==4
            def shortcut(shift=False):
                event = Gdk.Event.new(Gdk.EventType.KEY_PRESS)
                event.keyval = Gdk.KEY_z
                event.state = Gdk.ModifierType.CONTROL_MASK
                if shift:
                    event.state |= Gdk.ModifierType.SHIFT_MASK
                assert window.emit('key-press-event', event)

            entry = sidebar.xml.get_widget('a11')
            initial = entry.get_text()
            entry.grab_focus()
            entry.set_text('9.0')
            shortcut()
            assert entry.get_text() == initial and structure[0][0] == 2.5
            shortcut(shift=True)
            assert entry.get_text() == '9.0'
            entry.emit('activate')
            viewer.view.grab_focus()
            shortcut()
            assert str(structure.basis[0][0]) == initial
            shortcut()
            assert structure[0][0] != 2.5
            shortcut(shift=True)
            assert structure[0][0] == 2.5 and viewer.view.data['positions'][0][0] == 5.
            sidebar.text_button.set_active(True)
            sidebar.textview.grab_focus()
            pump()
            buffer = sidebar.textview.get_buffer()
            before = buffer.get_text(*buffer.get_bounds(), True)
            draft = 'Edited comment\n' + before.split('\n', 1)[1]
            buffer.begin_user_action()
            buffer.set_text(draft)
            buffer.end_user_action()
            assert structure.comment != 'Edited comment'
            shortcut()
            assert buffer.get_text(*buffer.get_bounds(), True) == before
            shortcut(shift=True)
            assert buffer.get_text(*buffer.get_bounds(), True) == draft
            sidebar.table_button.set_active(True)
            assert structure.comment == 'Edited comment'
            viewer.view.grab_focus()
            shortcut()
            assert structure.comment != 'Edited comment'
            shortcut(shift=True)
            assert structure.comment == 'Edited comment'
            print('PASS Build entry and POSCAR draft undo isolation and shared geometry history', flush=True)
            from io import StringIO
            from p4vasp.Structure import Structure
            original_order = [tuple(p) for p in structure]
            structure.info.allocate(2)
            structure.info[0].element = 'Cu'
            structure.info[0].atomspertype = 3
            structure.info[1].element = 'H'
            structure.info[1].atomspertype = 1
            structure.info[1].mass = 1.008
            structure.setSelective()
            structure.selective[3] = [False, True, False]
            owner.updateSystem()
            sidebar.updateStructure()
            view = sidebar.treeview
            pump()
            view.grab_focus()
            selection().setSelection([3])
            selection().notify(None)
            path0 = Gtk.TreePath.new_from_indices([0])
            area = view.get_cell_area(path0, view.get_column(0))
            x, y = view.convert_bin_window_to_widget_coords(area.x + 4, area.y + area.height - 2)
            context = Gdk.DragContext()
            view.emit('drag-begin', context)
            with patch.object(Gtk, 'drag_get_source_widget', return_value=view), \
                    patch.object(Gdk, 'drag_status'), patch.object(Gtk, 'drag_finish') as finish:
                assert view.emit('drag-motion', context, x, y, 0)
                dest, position = view.get_drag_dest_row()
                assert dest.get_indices() == [0] and position == Gtk.TreeViewDropPosition.AFTER
                assert view.emit('drag-drop', context, x, y, 0)
                finish.assert_called_once_with(context, True, False, 0)
            view.emit('drag-end', context)
            assert [tuple(p) for p in structure] == [original_order[i] for i in (0, 3, 1, 2)]
            assert selection().getAtoms() == [1] and sidebar.treeselect.count_selected_rows() == 1
            assert viewer.view.data['symbols'] == ['Cu', 'H', 'Cu', 'Cu']
            assert structure.info[1].mass == 1.008
            poscar = structure.toString()
            assert poscar.splitlines()[5:7] == ['Cu H Cu', ' 1 1 2']
            saved = Structure()
            saved.read(StringIO(poscar))
            assert saved.selective[1] == [False, True, False]
            assert [tuple(p) for p in saved] == [tuple(p) for p in structure]
            shortcut()
            assert [tuple(p) for p in structure] == original_order
            assert structure.atomspertype == [3, 1] and selection().getAtoms() == [3]
            shortcut(shift=True)
            assert structure.atomspertype == [1, 1, 2] and selection().getAtoms() == [1]
            sidebar.move_atom_rows([1], 4)
            assert structure.atomspertype == [3, 1] and selection().getAtoms() == [3]
            assert [tuple(p) for p in structure] == original_order
            sidebar.move_atom_rows([1, 3], 0)
            assert [tuple(p) for p in structure] == [original_order[i] for i in (1, 3, 0, 2)]
            assert structure.atomspertype == [1, 1, 2]
            print('PASS Build GTK row drop, mixed species POSCAR roundtrip, flags and undo/redo', flush=True)

        window.check_resize()
        image=cairo.ImageSurface(cairo.FORMAT_ARGB32,window.get_allocated_width(),window.get_allocated_height())
        window.draw(cairo.Context(image))
        image.write_to_png('/tmp/p4vasp-workspace-'+applet_class.__name__+'.png')
    click('StructureWindowApplet')
    assert frame.embedded_applet is owner and viewer.widget.get_parent() is frame.applet_box
    assert viewer.view.rotation==rotation
    assert path.read_text() == FIXTURE
    print('PASS: CONTCAR Measure, in-window Show/Control/Build, shared selection and camera, and live Build edit',flush=True)
os._exit(0)
