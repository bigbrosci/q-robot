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



from math import *
from p4vasp.graph import *
#from p4vasp.GraphCanvas import *
#from p4vasp.store import *
from p4vasp.applet.Applet import *
from p4vasp.applet.GraphWindowApplet import *
from functools import reduce
from p4vasp import convergence_data
from p4vasp.Selection import SelectionListener, selection
from p4vasp.i18n import tr

class ForcesConvergenceApplet(GraphWindowApplet,SelectionListener):
    menupath=["Analysis","Forces convergence"]
    def __init__(self):
        GraphWindowApplet.__init__(self)
#    self.gladefile="graphapplet.glade"
#    self.gladename="applet_frame"
        self.world_name="fconvergence"
        self.required=["NAME"]
        self.show_selected=True
        self.selected_rows=[]

    def initUI(self):
        GraphWindowApplet.initUI(self)
        mitem=gtk.MenuItem(label="Show")
        menu=gtk.Menu()
        mitem.set_submenu(menu)
        item=gtk.CheckMenuItem(label="Forces on selected atoms")
        item.set_active(self.show_selected)
        item.connect("toggled",self.selected_handler_)
        menu.append(item)
        item.show()
        self.menubar.append(mitem)
        mitem.show()

    def selected_handler_(self,w):
        self.show_selected=w.get_active()
        self.updateSystem()

    def selectedAtoms(self):
        """Indices of the atoms selected in the structure view (periodic images count once)."""
        atoms=[]
        for atom in selection().getAtoms():
            if atom not in atoms:
                atoms.append(atom)
        return atoms

    def notifyAtomSelection(self,sel,origin):
        if self.show_selected:
            self.updateSystem()

    def updateSystem(self,x=None):
        schedule(self.updateSystemGen(x))

    def updateSystemGen(self,x=None):
        msg().status("Update System in Forces Convergence applet")
        yield 1
        system=self.system
        self.world[0].subtitle=""
#    self.window_world[0].subtitle=""
        yield 1

        if system is not None:
            name=system.current("NAME")
            if name is not None:
                self.world[0].subtitle="(%s)"%name
#       self.window_world[0].subtitle="(%s)"%name


            avgf=[]
            maxf=[]

            yield 1
            forces=system.FORCES_SEQUENCE_L
            if forces is not None:
                for i in range(len(forces)):
                    msg().step(i+1,len(forces))
                    if forces[i] is not None:
                        f=[x for x in forces[i] if len(x)==3]
                        f=[sqrt(x[0]*x[0]+x[1]*x[1]+x[2]*x[2]) for x in f]
                        maxf.append((i+1,max(f)))
                        avgf.append((i+1,float(reduce(lambda x,y:x+y,f))/len(f)))
                    yield 1
            self.world[0].data=[]
            avgset=Set()
            avgset.data=avgf
            avgset.color=1
            avgset.line_color=1
            avgset.legend="average"
            maxset=Set()
            maxset.data=maxf
            maxset.color=2
            maxset.line_color=2
            maxset.legend="maximal"
            self.world[0].append(avgset)
            self.world[0].append(maxset)
            graphdata=[avgf,maxf]
            # Forces on the atoms selected in the structure view (same as V2
            # Analysis > Convergence > Forces on selected atoms): average and maximum |F|.
            self.selected_rows=[]
            atoms=self.selectedAtoms() if self.show_selected else []
            if atoms and forces is not None:
                data=dict(forces=[None if forces[i] is None else
                                  [tuple(float(v) for v in a) for a in forces[i] if len(a)==3]
                                  for i in range(len(forces))])
                self.selected_rows=convergence_data.atom_forces(data,atoms)
                savg=Set()
                savg.data=[(n,a) for n,a,m in self.selected_rows]
                savg.line_color=3
                savg.legend=tr("average (selected atoms)")
                smax=Set()
                smax.data=[(n,m) for n,a,m in self.selected_rows]
                smax.line_color=4
                smax.legend=tr("maximum (selected atoms)")
                self.world[0].append(savg)
                self.world[0].append(smax)
                graphdata+=[savg.data,smax.data]
                self.world[0].subtitle=(self.world[0].subtitle+"  " if self.world[0].subtitle else "")+\
                    tr("atoms %s")%" ".join(str(i+1) for i in atoms[:12])+(" …" if len(atoms)>12 else "")
            # Hand the data to the canvas (sets in the order appended above);
            # assigning self.graphdata alone left the canvas with an empty list,
            # so no lines and template axes were drawn.
            self.setGraphData([graphdata])
            self.update()
        else:
            self.setGraphData([[]])
            self.update()
        self.viewAll()
        self.update()   # redraw with the fitted axes
        msg().status("OK")
        msg().step(0,1)


ForcesConvergenceApplet.store_profile=AppletProfile(ForcesConvergenceApplet,tagname="ForcesConvergence")
