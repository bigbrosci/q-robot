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


from p4vasp.util import ParseException
from p4vasp import *
from p4vasp.matrix import dihedral
from p4vasp.store import *
from p4vasp.applet.Applet import *
from p4vasp.Structure import *
from p4vasp.SystemPM import *
from p4vasp import gtk3 as gtk
from p4vasp.gtk3 import gobject
from p4vasp.gtk3 import Gtk
from p4vasp.gtk3.structure_view import StructureView, structure_data
from p4vasp.Selection import selection, SelectionListener

class DistanceTreeModel(gtk.GenericTreeModel):
    def __init__(self,s,sel):
        '''constructor for the model.'''
        gtk.GenericTreeModel.__init__(self)
        self.s=s
        self.sel=sel

    # the implementations for TreeModel methods are prefixed with on_
    def on_get_flags(self):
        '''returns the GtkTreeModelFlags for this particular type of model'''
        return gtk.TREE_MODEL_LIST_ONLY
    def on_get_n_columns(self):
        return len(self.sel)+1
    def on_get_column_type(self, index):
        '''returns the type of a column in the model'''
        return gobject.TYPE_STRING

    def on_get_path(self, node):
        '''returns the tree path (a tuple of indices at the various
        levels) for a particular node.'''
        return (node,)
    def on_get_iter(self, path):
        '''returns the node corresponding to the given path.  In our
        case, the node is the path'''
        return path[0]
    def on_get_value(self, node, column):
        '''returns the value stored in a particular column for the node'''
        if node>=len(self.sel) or column>=self.on_get_n_columns():
            return "<span background=\"#ffffff\" foreground=\"#333333\">?</span>"
        if column>0:
            i,nx,ny,nz=self.sel[node]
            v1=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
#         print "from %3d (%3d %3d %3d)\n  %s\n  %s"%(i,nx,ny,nz,str(self.s[i]),str(v1))
            i,nx,ny,nz=self.sel[column-1]
            v2=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
#         print "to   %3d (%3d %3d %3d)\n  %s\n  %s"%(i,nx,ny,nz,str(self.s[i]),str(v2))
            l=(v1-v2).length()
#         print "     length=%+14.8f delta=%s"%(l,str(v1-v2))
            if l==0:
                return "<span background=\"#ffffce\" foreground=\"#0000ff\"><tt>    0       </tt></span>"
            elif l<=3.0:
                return "<span background=\"#ffffce\" foreground=\"#000000\"><tt>%12.6f</tt></span>"%l
            else:
                return "<span background=\"#ffffff\" foreground=\"#000000\"><tt>%12.6f</tt></span>"%l

        else:
            i,nx,ny,nz=self.sel[node]
            return "<b>%d</b> (%d %d %d)"%(i,nx,ny,nz)
    def on_iter_next(self, node):
        '''returns the next node at this level of the tree'''
        node+=1
        if node<len(self.sel):
            return node
        return None
    def on_iter_children(self, node):
        '''returns the first child of this node'''
        if node is None and self.sel: # top of tree
            return 0
        return None
    def on_iter_has_child(self, node):
        '''returns true if this node has children'''
        return 0
    def on_iter_n_children(self, node):
        '''returns the number of children of this node'''
        return 0
    def on_iter_nth_child(self, node, n):
        '''returns the nth child of this node'''
        return None
    def on_iter_parent(self, node):
        '''returns the parent of this node'''
        return None

class ZMatTreeModel(DistanceTreeModel):
    def on_get_n_columns(self):
        return 4
    def on_get_value(self, node, column):
        '''returns the value stored in a particular column for the node'''
#        print "zmat",node,column,len(self.s)
        if node>=len(self.sel) or column>=self.on_get_n_columns():
            return "<span background=\"#ffffff\" foreground=\"#333333\">?</span>"
        if column>0:
            if node==0:
                return ""
            elif node==1 and column==1:
                try:
                    i,nx,ny,nz=self.sel[0]
                    v1=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    i,nx,ny,nz=self.sel[1]
                    v2=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    l=(v1-v2).length()
                    return "%12.6f"%l
                except:
                    msg().exception()
                    return "<span foreground=\"red\">???</span>"

            elif node==1 and column==2:
                return ""
            elif node==1 and column==3:
                return ""
            elif node==2 and column==1:
                try:
                    i,nx,ny,nz=self.sel[1]
                    v1=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    i,nx,ny,nz=self.sel[2]
                    v2=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    l=(v1-v2).length()
                    return "%12.6f"%l
                except:
                    msg().exception()
                    return "<span foreground=\"red\">???</span>"
            elif node==2 and column==2:
                try:
                    i,nx,ny,nz=self.sel[0]
                    a=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    i,nx,ny,nz=self.sel[1]
                    b=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    i,nx,ny,nz=self.sel[2]
                    c=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                except:
                    msg().exception()
                    return "<span foreground=\"red\">???</span>"
                try:
                    angle=(a-b).angle(c-b)*180.0/pi
                    return "%+5.2f"%angle
                except:
                    return "<i>undef.</i>"
            elif node==2 and column==3:
                return ""
            else:
                try:
                    i,nx,ny,nz=self.sel[node-3]
                    a=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    i,nx,ny,nz=self.sel[node-2]
                    b=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    i,nx,ny,nz=self.sel[node-1]
                    c=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                    i,nx,ny,nz=self.sel[node]
                    d=self.s[i]+self.s.basis[0]*nx+self.s.basis[1]*ny+self.s.basis[2]*nz
                except:
                    msg().exception()
                    return "<span foreground=\"red\">???</span>"
                if column==1:
                    l=(d-c).length()
                    return "%12.6f"%l
                elif column==2:
                    try:
                        angle=(b-c).angle(d-c)*180.0/pi
                        return "%+5.2f"%angle
                    except:
                        return "<i>undef.</i>"
                else:
                    try:
                        return "%+5.2f"%dihedral(a,b,c,d)
                    except:
                        return "<i>undef.</i>"
        else:
            i,nx,ny,nz=self.sel[node]
            return "<b>%d</b> (%d %d %d)"%(i,nx,ny,nz)


class MeasureApplet(Applet,SelectionListener):
    menupath=["Structure","Measure"]
    showmode=Applet.EMBEDDED_ONLY_MODE

    ZMAT_TYPE=1
    DIST_TYPE=2

    def __init__(self):
        Applet.__init__(self)
        self.gladefile="measure.glade"
        self.gladename="applet_frame"
        self.showtype=self.ZMAT_TYPE
        self.step=None
        self.measure_structure=None
        self.model_owner=None

    def notifyAtomSelection(self, sel,origin):
        if self.panel is not None:
            self.model_view.queue_draw()
            self.updateTable()

    def setSystem(self,s):
        if s is not self.system:
            self.step=None
            if self.system is not None:
                selection().setSelection([])
                selection().notify(self)
        self.system=s
        self.updateSystem()

    def updateSystem(self,x=None):
        if self.panel is None or not hasattr(self,'model_view'):
            return
        self.createStructureItems()
        self.updateModel()

    def updateModel(self):
        viewer=self.model_owner._cairo_window if self.model_owner is not None else None
        source=viewer.structure if viewer is not None else self.getCurrentStructure()
        self.measure_structure=None
        if viewer is None:
            self.model_view.data=None
            self.model_view.cancel_drag()
        self.model_hint.set_text('Open a structure to measure.')
        if source is not None and len(source):
            try:
                data=self.model_view.data if viewer is not None else structure_data(source)
                if viewer is None:
                    self.model_view.set_data(data)
                # Use the same physical positions and cell as the model.
                structure=Structure(source)
                structure.setCarthesian()
                for i,position in enumerate(data['positions']):
                    structure[i]=Vector(position)
                for i,vector in enumerate(data['cell']):
                    structure.basis[i]=Vector(vector)
                structure.scaling=[1.]
                self.measure_structure=structure
                self.model_hint.set_text('Point at an atom and press Space to select it. Esc clears the selection.')
            except (ValueError, TypeError, AttributeError, IndexError, ZeroDivisionError, OverflowError) as error:
                if viewer is None:
                    self.model_view.data=None
                self.model_hint.set_text('Preview unavailable: '+str(error))
        self.updateTable()

    def updateTable(self,x=None):
        s=self.measure_structure
        sel=tuple(item for item in selection() if s is not None and 0<=item[0]<len(s))
        if self.showtype==self.DIST_TYPE:
            self.showDistances(s,sel)
        else:
            self.showZMat(s,sel)

    def createStructureItems(self):
        menu=gtk.Menu()
        options=[]
        owner=self.model_owner
        system=owner.system if owner is not None else self.system
        if system is not None:
            if system.INITIAL_STRUCTURE is not None:
                options.append(('Initial positions',-1))
            if system.FINAL_STRUCTURE is not None:
                options.append(('Final positions',-2))
            seq=system.STRUCTURE_SEQUENCE_L
            if seq is not None:
                options.extend((f'Step {i+1}',i) for i in range(len(seq)))
        if owner is not None:
            if owner.sequencetype == owner.UNDEFINED_SEQUENCE:
                self.step=owner.index
            else:
                self.step={owner.INITIAL_SEQUENCE: -1, owner.FINAL_SEQUENCE: -2}.get(owner.sequencetype)
            if self.step not in [step for _,step in options] and owner._cairo_window.structure is not None:
                options.insert(0, ('Current model', self.step))
        steps=[step for _,step in options]
        if self.step not in steps:
            self.step=steps[0] if steps else None
        for label,step in options:
            item=gtk.MenuItem(label)
            item.connect("activate",self.on_structureitem_clicked_handler,step)
            menu.append(item)
            item.show()
        self.structureopt.set_menu(menu)
        self.structureopt.set_history(steps.index(self.step) if steps else -1)
        self.structureopt.set_sensitive(bool(steps))

    def showDistances(self,s,sel):
        view=self.treeview
        view.set_model(DistanceTreeModel(s,sel))
        for x in self.treeview.get_columns():
            view.remove_column(x)
        renderer = gtk.CellRendererText()
        column = gtk.TreeViewColumn("Atom (0-based)", renderer, markup=0)
        view.append_column(column)
        renderer = gtk.CellRendererText()
        for i in range(len(sel)):
            n,nx,ny,nz=sel[i]
            column = gtk.TreeViewColumn("%d (%d %d %d)"%(n,nx,ny,nz), renderer, markup=i+1)
            view.append_column(column)
        view.show()

    def showZMat(self,s,sel):
        view=self.treeview
        view.set_model(ZMatTreeModel(s,sel))
        for x in self.treeview.get_columns():
            view.remove_column(x)

        renderer = gtk.CellRendererText()
        column = gtk.TreeViewColumn("Atom (0-based)", renderer, markup=0)
        view.append_column(column)

        renderer = gtk.CellRendererText()
        column = gtk.TreeViewColumn("Distance (Å)", renderer, markup=1)
        view.append_column(column)

        renderer = gtk.CellRendererText()
        column = gtk.TreeViewColumn("Angle (°)", renderer, markup=2)
        view.append_column(column)

        renderer = gtk.CellRendererText()
        column = gtk.TreeViewColumn("Dihedral (°)", renderer, markup=3)
        view.append_column(column)

        view.show()

    def getCurrentStructure(self):
        # Use the system assigned to this applet.  The global current-system
        # accessor can still be None while the applet is being initialized.
        system=self.system
        if system is None:
            return None
        if self.step == -1:
            return system.INITIAL_STRUCTURE
        elif self.step == -2:
            return system.FINAL_STRUCTURE
        elif self.step is None:
            return None
        else:
            sequence=system.STRUCTURE_SEQUENCE_L
            if sequence is None or self.step < 0 or self.step >= len(sequence):
                return None
            return sequence[self.step]


    def initUI(self):
        self.view_box=self.xml.get_widget("view_box")
        self.model_hint=Gtk.Label(xalign=0,wrap=True,max_width_chars=28)
        self.model_hint.set_margin_start(8)
        self.model_hint.set_margin_bottom(6)
        model_box=self.xml.get_widget("model_box")
        if self.model_owner is not None:
            viewer=self.model_owner._cairo_window
            self.model_view=viewer.view
            self.model_view.editable=False
            self.model_tooltip=self.model_view.get_tooltip_text()
            self.model_view.set_tooltip_text(
                'Space toggles the atom under the pointer. Shift + left drag selects in a box. Esc clears.')
            self.view_tools=viewer.view_tools
            parent=viewer.widget.get_parent()
            if parent is not None:
                parent.remove(viewer.widget)
            model_box.pack_start(viewer.widget,True,True,0)
            viewer.on_structure_changed=self.updateSystem
        else:
            self.model_view=StructureView(self,editable=False)
            self.model_view.wrap_positions=False
            from p4vasp.gtk3.structure_window import PreviewViewControls
            self.view_tools=PreviewViewControls(self.model_view).createTools()
            model_box.pack_start(self.view_tools,False,False,0)
            model_box.pack_start(self.model_view,True,True,0)
        model_box.pack_start(self.model_hint,False,False,0)
        model_box.show_all()
        split=self.xml.get_widget("measure_split")
        split.set_wide_handle(True)
        for child in (split.get_child1(),split.get_child2()):
            split.child_set_property(child,'resize',True)
            split.child_set_property(child,'shrink',False)
        # A placeholder model is needed because initUI() runs before
        # setSystem(); updateTable() replaces it once the structure exists.
        self.model=DistanceTreeModel(Structure(),[])
        self.treeview,self.treeviewscrolled=self.make_treeview(self.model,self.xml.get_widget("treeview"))
        # ``Gtk.Box.add`` does not preserve the expand/fill packing that the
        # old Glade placeholder had under PyGTK.  It therefore leaves the
        # table at its natural two-row height even when the applet has spare
        # vertical space.  Pack it explicitly so three/four atom Z-matrices
        # show their angle and dihedral rows.
        self.view_box.pack_start(self.treeviewscrolled,True,True,0)
        self.zmat_button=self.xml.get_widget("zmat_button")
        self.dist_button=self.xml.get_widget("dist_button")

        self.structureopt=self.xml.get_widget("structureopt")
        if self.zmat_button.get_active():
            self.showtype=self.ZMAT_TYPE
        if self.dist_button.get_active():
            self.showtype=self.DIST_TYPE

        self.updateSystem()

    def on_structureitem_clicked_handler(self,item,step):
        if step != self.step:
            self.step=step
            owner=self.model_owner
            if owner is None:
                self.updateModel()
            elif step < 0:
                owner.setSequenceType(owner.INITIAL_SEQUENCE if step==-1 else owner.FINAL_SEQUENCE)
            else:
                owner.sequencetype=owner.UNDEFINED_SEQUENCE
                owner.setIndex(step)

    def destroyApplet(self):
        if self.model_owner is not None and self.panel is not None:
            viewer=self.model_owner._cairo_window
            viewer.on_structure_changed=None
            viewer.view.editable=True
            viewer.view.set_tooltip_text(self.model_tooltip)
            model_box=self.xml.get_widget("model_box")
            if viewer.widget.get_parent() is model_box:
                model_box.remove(viewer.widget)
        super().destroyApplet()

    def close_applet_handler(self,*arg):
        from p4vasp.applet import applets, getAppletFrame
        frame=getAppletFrame()
        if frame is not None and self.model_owner is not None:
            frame.openModelAction(None,'p4vasp.applet.StructureWindowApplet.StructureWindowApplet')
            return
        selected=list(selection())
        super().close_applet_handler(*arg)
        if frame is not None:
            applets().activate(applets().factory.create('p4vasp.applet.StructurePreviewApplet.StructurePreviewApplet'))
            selection().setSelection(selected)
            selection().notify(None)

    def on_show_toggled_handler(self,*arg):
        if self.zmat_button.get_active():
            self.showtype=self.ZMAT_TYPE
        if self.dist_button.get_active():
            self.showtype=self.DIST_TYPE
        self.updateTable()

    def make_treeview(self,model,view):
        # Create the view itself.
        if view is None:
            view = gtk.TreeView(model)
        renderer = gtk.CellRendererText()
        column = gtk.TreeViewColumn("#", renderer, text=0)
        column.set_resizable(0)
        view.append_column(column)

        view.show()

        # Create scrollbars around the view.
        scrolled = gtk.ScrolledWindow()
        scrolled.add(view)
        scrolled.show()

        return view,scrolled


MeasureApplet.store_profile=AppletProfile(MeasureApplet,tagname="Measure")
