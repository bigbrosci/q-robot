"""Compact hosted Control/Build layouts using the existing wired widgets."""
from p4vasp.gtk3 import Gtk
from gi.repository import Pango


def take(widget):
    parent=widget.get_parent()
    if parent is not None:parent.remove(widget)
    widget.set_halign(Gtk.Align.FILL)
    return widget


def box(*widgets):
    row=Gtk.Box(spacing=4)
    for widget in widgets:row.pack_start(take(widget),False,False,0)
    return row


def flow(*widgets,columns=8):
    row=Gtk.FlowBox();row.set_selection_mode(Gtk.SelectionMode.NONE)
    row.set_min_children_per_line(1);row.set_max_children_per_line(columns)
    row.set_column_spacing(3);row.set_row_spacing(3)
    for widget in widgets:row.add(take(widget))
    return row


def field(widget,width=7):
    widget.set_size_request(-1,-1)
    widget.set_width_chars(width);widget.set_max_width_chars(width+2)
    widget.set_hexpand(True)
    return widget


def choice(widget):
    for cell in widget.get_cells():
        if isinstance(cell,Gtk.CellRendererText):
            cell.set_property('ellipsize',Pango.EllipsizeMode.END)
            cell.set_property('width-chars',10);cell.set_property('max-width-chars',16)
    widget.set_hexpand(True)
    widget.connect('changed',lambda w:w.set_tooltip_text(w.get_active_text()))
    return widget


def grid_row(grid,row,label,widget):
    grid.attach(Gtk.Label(label=label,xalign=0),0,row,1,1)
    grid.attach(take(widget),1,row,1,1)


def section(label,content):
    frame=Gtk.Frame(label=label);content.set_border_width(4);frame.add(content)
    return frame


def compact_control(applet):
    get=applet.xml.get_widget;host=get('vbox2')
    utility=next((child for child in host.get_children() if isinstance(child,Gtk.Toolbar)),None)
    if utility is None:
        utility=Gtk.Toolbar(toolbar_style=Gtk.ToolbarStyle.ICONS,icon_size=Gtk.IconSize.SMALL_TOOLBAR)
        for name in ('pin_button','embedded_button','anim_button'):utility.insert(take(get(name)),-1)
        for name in ('toolbar1','toolbar2'):take(get(name))
    sequence=Gtk.Box(orientation=Gtk.Orientation.VERTICAL,spacing=4)
    sequence.pack_start(take(choice(get('structuremenu'))),False,False,0)
    sequence.pack_start(flow(*(get(name) for name in ('seq_first','seq_back','seq_entry','seq_forward','seq_last','play','stop'))),False,False,0)
    field(get('seq_entry'),5)
    sequence.pack_start(box(Gtk.Label(label='Speed:'),get('speedspin')),False,False,0)
    get('speedspin').set_width_chars(3)
    iso=Gtk.Grid(column_spacing=4,row_spacing=4)
    grid_row(iso,0,'Isosurface of:',choice(get('isomenu')))
    grid_row(iso,1,'Subtract:',box(field(get('subtrentry'),10),get('selectsubtr')))
    iso.attach(flow(box(Gtk.Label(label='Level:'),field(get('levelentry'),5)),
                    *(get(name) for name in ('minlevelbutton','avglevelbutton','maxlevelbutton','updateisobutton')),columns=5),0,2,2,1)
    grid_row(iso,3,'Downsample:',flow(*(box(Gtk.Label(label=axis),field(get(name),3)) for axis,name in zip('XYZ',('dsx_entry','dsy_entry','dsz_entry'))),columns=3))
    iso.attach(flow(*(get(name) for name in ('sample111','sample222','drawAsPointsButton'))),0,4,2,1)
    # Downsample presets for the isosurface grid (they do not repeat the cell).
    get('sample111').set_tooltip_text('Isosurface from every grid point (1x1x1): finest surface, slowest')
    get('sample222').set_tooltip_text('Isosurface from every second grid point along x, y and z (2x2x2): '
                                      'about 8× faster, coarser surface')
    for name in ('dsx_entry','dsy_entry','dsz_entry'):
        get(name).set_tooltip_text('Use every n-th grid point of the charge density along this axis for the isosurface')
    choice(get('arrowstypemenu'))
    sizes=flow(get('frame3'),get('frame5'),columns=2)
    for child in host.get_children():host.remove(child)
    if utility is not None:host.pack_start(utility,False,False,0)
    host.pack_start(section('Structure step',sequence),False,False,0)
    host.pack_start(section('Isosurface',iso),False,False,0)
    host.pack_start(sizes,False,False,0)
    # The old table reserves height using the narrowest FlowBox layout, even
    # when its children have wrapped into fewer rows at the allocated width.
    # A vertical Box propagates height-for-width requests to the viewport.
    take(host)
    frame=get('frame2');frame.remove(get('table1'));frame.add(host)
    host.show_all()


def compact_builder(applet):
    get=applet.xml.get_widget
    header=get('table1');parent=header.get_parent()
    controls=flow(box(Gtk.Label(label='Coordinates:'),get('direct_button'),get('carthesian_button')),
                  box(Gtk.Label(label='View:'),get('table_button'),get('text_button')),
                  get('selective_button'),box(get('pin_button'),get('embedded_button')),columns=4)
    creation=flow(get('new_specie_button'),get('new_atom_button'),box(get('label1'),field(get('specie_entry'),3)),columns=3)
    top=Gtk.Box(orientation=Gtk.Orientation.VERTICAL,spacing=3)
    top.pack_start(controls,False,False,0);top.pack_start(creation,False,False,0)
    parent.remove(header);parent.pack_start(top,False,False,0);parent.reorder_child(top,0)
    applet.header_table=top
    matrix=Gtk.Grid(column_spacing=4,row_spacing=3)
    for i in range(3):
        matrix.attach(Gtk.Label(label='a%d:'%(i+1),xalign=0),0,i,1,1)
        for j in range(3):matrix.attach(take(field(get('a%d%d'%(i+1,j+1)),7)),j+1,i,1,1)
    actions=flow(*(get(name) for name in ('sel_button','unsel_button','del_button','rescale_button','cuc_button','tuc_button','remove_duplicate_button')),columns=4)
    old=get('table2');parent=old.get_parent();parent.remove(old)
    lattice=Gtk.Box(orientation=Gtk.Orientation.VERTICAL,spacing=3)
    lattice.pack_start(matrix,False,False,0);lattice.pack_start(actions,False,False,0)
    parent.pack_start(lattice,False,False,0);parent.reorder_child(lattice,0)
    view=applet.treeview
    for index,column in enumerate(view.get_columns()):
        column.set_sizing(Gtk.TreeViewColumnSizing.FIXED)
        column.set_min_width(28 if index>=5 else 42)
        column.set_fixed_width(30 if index>=5 else (48 if index in (0,1) else 64))
        column.set_expand(index in (2,3,4))
        if index==0:
            column.set_title('Atom')
            label=Gtk.Label(label='Atom');label.set_tooltip_text('Zero-based atom index')
            column.set_widget(label);label.show()
        for cell in column.get_cells():
            cell.set_property('xpad',2)
            if index in (2,3,4):
                cell.set_property('ellipsize',Pango.EllipsizeMode.END)
                column.set_cell_data_func(cell,lambda col,renderer,model,it,n:renderer.set_property('text','%.6g'%model.get_value(it,n)),index)
                cell.connect('editing-started',lambda renderer,entry,path,n=index:entry.set_text(repr(float(view.get_model()[path][n]))))
    applet.treeviewscrolled.set_policy(Gtk.PolicyType.NEVER,Gtk.PolicyType.AUTOMATIC)
    get('scrolledwindow1').set_policy(Gtk.PolicyType.NEVER,Gtk.PolicyType.AUTOMATIC)
    applet.textview.set_wrap_mode(Gtk.WrapMode.WORD_CHAR)
    view.set_tooltip_text('Atom indices start at 0. Coordinates display six significant digits; editing shows full stored precision.')
    top.show_all();lattice.show_all()
