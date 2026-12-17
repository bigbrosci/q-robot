#!/usr/bin/env python3
# Copyright (C) 2003 Orest Dubay <orest.dubay@univie.ac.at>




# Dispatch headless commands before importing any GTK/FLTK UI modules.
import sys
if __name__ == "__main__":
    cli_args = sys.argv[1:]
    if cli_args in (['--version'], ['-V']):
        from p4vasp.version import version_text
        print(version_text())
        raise SystemExit(0)
    if cli_args and cli_args[0] in ('potcar', 'pp'):
        from p4vasp.potcar_cli import main as potcar_main
        raise SystemExit(potcar_main(cli_args[1:]))
    from p4vasp.vasp_tools_launcher import is_tools_command
    if is_tools_command(cli_args):
        from p4vasp.vasp_tools_launcher import main as tools_main
        raise SystemExit(tools_main(cli_args))
    if cli_args and cli_args[0] == 'relax':
        from p4vasp.mlip_launcher import main as relax_main
        raise SystemExit(relax_main(cli_args[1:]))
    if cli_args and cli_args[0] == 'analyze':
        from p4vasp.analysis_cli import main as analyze_main
        raise SystemExit(analyze_main(cli_args[1:]))
    if cli_args and cli_args[0] == 'bulk':
        from p4vasp.bulk_cli import main as bulk_main
        raise SystemExit(bulk_main(cli_args[1:]))
    if cli_args and cli_args[0] == 'slab':
        from p4vasp.slab_cli import main as slab_main
        raise SystemExit(slab_main(cli_args[1:]))
    if cli_args and cli_args[0]=='--surface-replay':
        from p4vasp.surface_cli import main as surface_main
        raise SystemExit(surface_main(cli_args[1:]))
    if cli_args and cli_args[0]=='--dos-analysis':
        from p4vasp.dos_cli import main as dos_main
        raise SystemExit(dos_main(cli_args[1:]))
    if cli_args and cli_args[0] == '--check-runtime':
        from p4vasp.windows_check import main as check_runtime
        check_runtime(cli_args[1:])
    if cli_args and cli_args[0] == '--check-models':
        from p4vasp.windows_model_check import main as check_models
        check_models(cli_args[1:])
    if cli_args and cli_args[0] == '--check-gui':
        from p4vasp.windows_check import prepare_gui_check
        prepare_gui_check(cli_args[1:])
    if any(a in ("-o", "--output", "-h", "--help") or
           a.startswith("--output=") or (a.startswith("-o") and len(a)>2)
           for a in cli_args):
        from p4vasp.render_cli import main as render_main
        raise SystemExit(render_main(cli_args))

    from p4vasp.dos_cli import is_dos_command
    if is_dos_command(cli_args):
        from p4vasp.dos_cli import main as dos_main
        raise SystemExit(dos_main(cli_args))

# GTK3 is the only supported GUI runtime.
try:
    import gi
    gi.require_version("Gtk", "3.0")
    gi.require_foreign("cairo")
except (ImportError, ValueError) as error:
    raise SystemExit("GTK3/PyGObject with Cairo is required. On Ubuntu/Debian run: "
                     "sudo apt-get install python3-gi python3-gi-cairo python3-cairo gir1.2-gtk-3.0\n"
                     + str(error))

import sys
from p4vasp import *
from   p4vasp.SystemPM import *
import p4vasp.piddle.piddleGTK3 as piddleGTK3
#import p4vasp.GraphPM
from   p4vasp.setupstore import * # dead module
import p4vasp.util
#import p4vasp.graph
#import p4vasp.Structure
import p4vasp.Selection
import p4vasp.message
import p4vasp.i18n
from   p4vasp.applet import *
#from   p4vasp.applet.AppletTree import *
#import p4vasp.repository as repository
from   p4vasp.applet.SelectionApplet import *
from p4vasp import gtk3 as gtk
from p4vasp.gtk3 import gobject
import os.path
import os
import time
import traceback
import urllib.parse

try:
    import _cp4vasp
    import cp4vasp
except:
    pass


class FrameMessageDriver(p4vasp.message.MessageDriver):
    def __init__(self,xml,logfile=p4vasp.message.DummyFile(),closeflag=0):
        p4vasp.message.MessageDriver.__init__(self,logfile,closeflag)
        self.progressbar          = xml.get_widget("progressbar")
        self.progressbar.set_pulse_step(0.1)
        self.statusbar            = xml.get_widget("statusbar")
        from p4vasp.gtk3.theme import mark
        mark(self.statusbar,"p4v-statusbar")
        self.consoleout=0
        self.progressbar.set_no_show_all(True)
        self.progressbar.hide()
        from p4vasp.gtk3.daily_status import DailyStatus
        self.daily_status = DailyStatus(self.statusbar)

    def status(self,txt):
        self.daily_status.status(txt)
        self.logfile.write("STATUS:%s\n"%p4vasp.message.indent(txt,"       "))
        self.logfile.flush()

    def error(self,txt):
        self.daily_status.error(txt)
        if (self.consoleout):
            stdout.write("ERROR : %s\n"%p4vasp.message.indent(txt,"       "))
            stdout.flush()
        self.logfile.write("ERROR : %s\n"%p4vasp.message.indent(txt,"       "))
        self.logfile.flush()

    def step(self, step=None,total=None):
        if (step is None) or (total is None) or (total<=0):
            self.progressbar.show()
            self.progressbar.pulse()
            self.pstep+=1
        else:
            self.progressbar.set_visible(0 < step < total)
            self.progressbar.set_fraction(float(step)/float(total))
            if step:
                self.progressbar.set_text("%s/%s"%(str(step),str(total)))
            else:
                self.progressbar.set_text("")

    def message(self,txt):
        if self.consoleout:
            print(txt)
        self.logfile.write("MSG   :%s\n"%p4vasp.message.indent(txt,"       "))
        self.logfile.flush()

    def confirm(self,txt):
        self.logfile.write("CMSG  :%s\n"%p4vasp.message.indent(txt,"       "))
        self.logfile.flush()
        dialog=gtk.MessageDialog(None,gtk.DIALOG_DESTROY_WITH_PARENT,
        gtk.MESSAGE_INFO,gtk.BUTTONS_OK ,txt)
        dialog.run()
        dialog.destroy()

    def confirm_error(self,txt):
        print(("Error:",txt))
        self.logfile.write("CERR  :%s\n"%p4vasp.message.indent(txt,"       "))
        self.logfile.flush()
        dialog=gtk.MessageDialog(None,gtk.DIALOG_DESTROY_WITH_PARENT,
        gtk.MESSAGE_ERROR,gtk.BUTTONS_CLOSE ,txt)
        dialog.run()
        dialog.destroy()

    def exception(self,etype=None,value=None,trace=None):
        if etype is None:
            etype,value,trace=sys.exc_info()
        if self.consoleout:
            traceback.print_exception(etype,value,trace)
        txt=join(traceback.format_exception(etype,value,trace))
        self.logfile.write("EXCEPT:%s\n"%p4vasp.message.indent(txt,"       "))
        self.logfile.flush()

    def __del__(self):
        self.logfile.flush()
        self.logfile.close()

class Frame(SystemListListener):
    MODEL_ACTIONS = {
        'p4vasp.applet.StructureWindowApplet.StructureWindowApplet': 'show',
        'p4vasp.applet.StructureWindowControlApplet.StructureWindowControlApplet': 'control',
        'p4vasp.applet.BuilderApplet.BuilderApplet': 'build',
        'p4vasp.applet.MeasureApplet.MeasureApplet': 'measure',
    }

    def __init__(self):
        import os
        sep=os.sep
        self.gladefile="frame.glade"
        self.atomtypes=getAtomtypes()
        self.gladename="frame_box"
        self.xml=None
        self.applet_box=None
        self.embedded_applet=None
        self.model_owner=None
        self.menubar=None
        self.root_widget=None
        self.systemitems=[]
        self.system_item_targets=[]
        self.system_list_panel=None
        self.load_system_fileselection=None
        self.init3d_flag=0
        self.last_system_path=""

    def init3d(self):
        if not self.init3d_flag:
            from p4vasp.gtk3.macos import configure_event_loop
            configure_event_loop()
            from p4vasp.gui_environment import configure_wsl_cursor
            configure_wsl_cursor(gtk.Gtk.Settings.get_default())
            _cp4vasp.VisInit()
            if _cp4vasp.checkThreadsSupport():
                _cp4vasp.VisMainLoopInThread()
            else:
                gobject.idle_add(self.update3d)
            self.init3d_flag=1

    def update3d(self,*p):
        _cp4vasp.VisCheck()
        gobject.idle_add(self.update3d)

    def addSystem(self,ss):
#    print "addSystem",ss.URL
        systemlist().append(ss)
    def notifySystemListUpdated(self,l):
        self.updateSystemListMenu()
    def updateSystemListMenu(self):
        for x in self.systemitems:
            self.system_menu.remove(x)
            x.destroy()
        self.systemitems=[]
        #print "updateSystemListMenu"
        for ss in systemlist():
            name=ss.NAME
            if name is None:
                name="???"
            p=ss.URL
            if p is None:
                p=""
            else:
                p=" (%s)"%p
            name="%s%s"%(name,p)
            name=name.replace("_","__")
            item=gtk.MenuItem(name)
            item.connect("activate",self._system_activate,ss)
            self.system_menu.append(item)
            item.show()
#      item.activate()
            self.systemitems.append(item)

        self.system_item_targets=list(systemlist())
        self.system_options.show_all()
#    self.system_options.set_history(len(systemlist())-1)
#
        self.system_options.set_history(0)
        if self.system_list_panel is not None:
            self.system_list_panel.update(systemlist(),getCurrentSystemPM())

    def notifySystemActivated(self,l,system):
        # Keep the dropdown and the side list on the system activated from
        # either of them, or from elsewhere (loading, the startup preview).
        for i,x in enumerate(self.system_item_targets):
            if x is system:
                if self.system_options.get_history()!=i:
                    self.system_options.set_history(i)
                break
        if self.system_list_panel is not None:
            self.system_list_panel.set_current(system)

    def _system_activate(self,menuitem,system):
#    print "activate system",system.NAME
#    self.current_system=system
        systemlist().activate(system)

#    for x in self.appletlist:
#    for x in applets():
#      if id(x.system)!=id(system):
#        x.setSystem(system)

    def button_press_event_Handler(self,w,e):
        if self.embedded_applet is not None:
            try:
                self.embedded_applet.button_press_event_Handler(w,e)
            except AttributeError:
                pass
            except:
                msg().exception()
    def button_release_event_Handler(self,w,e):
        if self.embedded_applet is not None:
            try:
                self.embedded_applet.button_release_event_Handler(w,e)
            except AttributeError:
                pass
            except:
                msg().exception()

    def motion_notify_event_Handler(self,w,e):
#    print "motion",e.type,e.x,e.y
        if self.embedded_applet is not None:
            try:
                self.embedded_applet.motion_notify_event_Handler(w,e)
            except AttributeError:
                pass
            except:
                msg().exception()
    def createFrame(self):
        try:
            xml=p4vasp.util.loadGlade(self.gladefile,self.gladename)
        except:
            msg().exception()
            msg().error("Unable to create Glade object from %s, %s"%(self.gladefile,self.gladename))
#      msg().error("Glade error in %s"%(self.name))
            return None
        self.xml=xml

        # Automatic file logging disabled; restore the next line to re-enable it.
        # setMessageDriver(FrameMessageDriver(xml,"p4vasp.log"))
        setMessageDriver(FrameMessageDriver(xml))

        self.connect_signals(xml)
#    self.notebook=xml.get_widget("notebook")
#    self.notebook.remove_page(0)
        self.applet_box=xml.get_widget("applet_box")
        self.root_widget=xml.get_widget(self.gladename)
        event_mask=    (  gtk.gdk.BUTTON_PRESS_MASK
                        | gtk.gdk.BUTTON_RELEASE_MASK
                        | gtk.gdk.KEY_PRESS_MASK
                        | gtk.gdk.POINTER_MOTION_MASK
                        #| gtk.gdk.POINTER_MOTION_HINT_MASK
                        )
        w=gtk.Window()
        w.set_events(event_mask)
        w.connect("destroy",self.quitNow)
        w.connect("motion_notify_event", self.motion_notify_event_Handler)
        w.connect("button_press_event", self.button_press_event_Handler)
        w.connect("button_release_event", self.button_release_event_Handler)
        w.connect("focus_in_event", self.focus_in_event_Handler)
        w.add(self.root_widget)
        self.root_window=w
        from p4vasp.gtk3.structure_shortcuts import StructureShortcuts
        StructureShortcuts(w,self.show_save_system_fileselection,getCurrentSystemPM)
        # F5 = File > Reload data (as V2)
        self.accel_group=gtk.AccelGroup()
        w.add_accel_group(self.accel_group)
        reload_item=xml.get_widget("reload")
        if reload_item is not None:
            from p4vasp.gtk3 import Gdk
            reload_item.add_accelerator("activate",self.accel_group,Gdk.KEY_F5,0,gtk.AccelFlags.VISIBLE)
        from p4vasp.gtk3.file_drop import enable_file_drop
        enable_file_drop(w,self.openDroppedPathsByUser)


#    self.createAppletTree()
        self.system_options=xml.get_widget("system_menu")
        self.selection_entry=xml.get_widget("selection_entry")
        self.selection_set=xml.get_widget("selection_set")
        self.selection_none=xml.get_widget("selection_none")
        self.system_menu=self.system_options.get_menu()
#    self.system_options.set_menu(menu)
        self.system_options.show()
        self.createSystemListPanel(xml)
        self.menubar=xml.get_widget("menubar")
        self.toolbar=xml.get_widget("toolbar")
        from p4vasp.gtk3.theme import mark
        mark(self.toolbar,"p4v-sidebar");mark(self.menubar,"p4v-menubar")
        # File icons are 32 px; use the same size for theme/stock icons too.
        self.toolbar.set_icon_size(gtk.IconSize.DND)
        self.toolbar_size_group=gtk.SizeGroup(mode=gtk.SizeGroupMode.BOTH)
        from p4vasp.gtk3.icons import style_sidebar
        style_sidebar(self.toolbar)   # modern app tiles, or the original pictures (Settings › General › Icons)
        for button in self.toolbar.get_children():
            if isinstance(button,gtk.ToolButton):
                self.toolbar_size_group.add_widget(button)

        # Automatic file logging disabled; restore the next line to re-enable it.
        # setMessageDriver(FrameMessageDriver(xml,"p4vasp.log"))
        setMessageDriver(FrameMessageDriver(xml))
        w.show_all()
        systemlist().addSystemListListener(self)
        return self.root_widget

    def connect_signals(self,x):
        x.signal_connect('quit_now',             self.quitNow)
        x.signal_connect('hide_widget',          self.hide_widget)
        x.signal_connect('show_widget',          self.show_widget)
        x.signal_connect('show_about_dialog',    self.show_about_dialog)
        x.signal_connect('show_license_dialog',  self.show_license_dialog)
        x.signal_connect('show_load_system_fileselection',
                                              self.show_load_system_fileselection)
        x.signal_connect('show_save_system_fileselection',
                                              self.show_save_system_fileselection)
        x.signal_connect('load_system_selected', self.load_system_selected)
        x.signal_connect('save_system_selected', self.save_system_selected)
        x.signal_connect('on_reload_activate',   self.on_reload_activate)
        x.signal_connect('show_applet',          self.on_show_applet)
        x.signal_connect('ext_applet',           self.on_ext_applet)
        x.signal_connect('on_commitbutton_clicked',self.quickCommit)

    def focus_in_event_Handler(self,w,event):
#    print "focus",event.type
        if self.embedded_applet is not None:
            applets().activate(self.embedded_applet)

    def on_show_applet(self,*arg):
        print(("on_show_applet",arg))
    def on_ext_applet(self,*arg):
        print(("on_ext_applet",arg))

    def createSubmenus(self,l):
        i=gtk.MenuItem(l[0])
        i.set_name(l[0])
        if len(l)>1:
            menu=gtk.Menu()
            menu.show()
            i.set_submenu(menu)
            menu.add(self.createSubmenus(l[1:]))
        i.show()
        return i

    def getMenuItem(self,l,m=None):
        if m is None:
            m=self.menubar
        if len(l) == 0:
            return None
        ch=m.get_children()
        for x in ch:
            if x.get_name()==l[0]:
                if len(l)>1:
                    return self.getMenuItem(l[1:],x.get_submenu())
                else:
                    return x
        m.add(self.createSubmenus(l))
        return self.getMenuItem(l,m)

    # One Analysis menu for result analysis (user request 2026-12-11); it
    # replaces the former Electronic, Convergence and Mechanics menus.
    # Labels are the applets' menupath[-1]; None is a separator.  An Analysis
    # applet missing from this list is appended at the end.
    from p4vasp.gtk3.analysis_hub import menu_order as _analysis_menu_order
    ANALYSIS_ORDER=_analysis_menu_order()   # same groups as the Analysis page

    def buildAnalysisMenu(self,entries):
        """entries: {label: applet class} for menupath ['Analysis', label]."""
        if not entries:
            return
        menu=gtk.Menu()
        top=self.getMenuItem(['Analysis'])
        top.set_submenu(menu)
        labels=[l for l in self.ANALYSIS_ORDER if l is None or l in entries]
        labels+=[l for l in entries if l not in self.ANALYSIS_ORDER]
        previous=None
        for label in labels:
            if label is None:
                if previous not in (None,'---'):
                    menu.append(gtk.SeparatorMenuItem())
                    previous='---'
                continue
            item=gtk.MenuItem(label)
            item.set_name(label)
            item.connect("activate",startApplet,entries[label],self)
            menu.append(item)
            previous=label
        if previous=='---':
            menu.remove(menu.get_children()[-1])
        menu.show_all()

    def createHelpMenu(self):
        # Settings opens straight to the chosen page of the settings window.
        self.getMenuItem(['Settings','General']).connect('activate',lambda *_:self.show_settings(page='general'))
        self.getMenuItem(['Settings','Elements']).connect('activate',lambda *_:self.show_settings(page='elements'))
        self.getMenuItem(['Settings']).set_right_justified(1)
        helpitem=gtk.MenuItem("About")
        helpitem.set_name("About")   # so getMenuItem(['About', ...]) finds it
        helpitem.set_right_justified(1)
        helpmenu=gtk.Menu()
        about=gtk.MenuItem("About p4vasp")
        lic=gtk.MenuItem("License agreement")
        acknowledgment=gtk.MenuItem("Acknowledgment")
        self.menubar.add(helpitem)
        helpitem.set_submenu(helpmenu)
        helpmenu.add(about)
        helpmenu.add(lic)
        helpmenu.add(acknowledgment)
        for item in (about,lic,acknowledgment):
            item.set_name(p4vasp.i18n.source(item.get_label()))  # English name; the label may be translated
        about.connect("activate",self.show_about_dialog)
        lic.connect("activate",self.show_license_dialog)
        acknowledgment.connect("activate",self.show_acknowledgment_dialog)
        helpitem.show_all()
        # Community: its own menu right of About (moved out of About 2026-12-15),
        # holding QQ群 / 微信群 and all the QR cards; 公众号 stays on the bar.
        from p4vasp.gtk3.community import MENU_SHORTCUTS, COMMUNITY_MENU, load_chinese_font
        load_chinese_font()
        communityitem=gtk.MenuItem("Community")
        communityitem.set_name("Community")
        communitymenu=gtk.Menu()
        communityitem.set_submenu(communitymenu)
        self.menubar.add(communityitem)
        for label,contacts in MENU_SHORTCUTS:
            item=gtk.MenuItem(label)
            item.set_name(label)
            item.connect("activate",lambda _item,label=label,contacts=contacts:self.show_contact(label,contacts))
            if label in COMMUNITY_MENU:
                communitymenu.add(item)
            else:
                self.menubar.add(item)
            item.show()
        communitymenu.add(gtk.SeparatorMenuItem())
        allcodes=gtk.MenuItem("All QR codes")
        allcodes.set_name("All QR codes")
        allcodes.connect("activate",self.show_community_dialog)
        communitymenu.add(allcodes)
        communityitem.show_all()
        # 使用教程 after 微信群: links to www.bigbrosci.com / www.bigbrosci.cn.
        from p4vasp.gtk3.community import TUTORIAL_LABEL
        item=gtk.MenuItem(TUTORIAL_LABEL)
        item.set_name(TUTORIAL_LABEL)
        item.connect("activate",self.show_tutorial)
        self.menubar.add(item)
        item.show()

    def show_settings(self,*args,page='general'):
        dialog=getattr(self,'_settings_dialog',None)
        if dialog is None:
            from p4vasp.gtk3.element_table import ElementSettings
            dialog=ElementSettings(self.root_window)
            self._settings_dialog=dialog
            dialog.connect('destroy',lambda *_:setattr(self,'_settings_dialog',None))
        dialog.show_page(page)
        dialog.present()
        return dialog


    def saveSetup(self,f="setup.xml",closeflag=0,obj=None):
        if obj is None:
            obj=[systemlist(),applets()]
        if type(f) is StringType:
            f=open(f,"w")
            closeflag=1
        sp=SetupProfile()
        sp.dump(obj,f)
        if closeflag:
            f.close()

#  def loadSetup(self,url="setup.xml"):
#    dom=p4vasp.util.parseXMLfromURL(url)
#    sp=SetupProfile()
#    sp.frame=self
#    obj=sp.retrieve(dom.documentElement)
#    sp.cleanReftables()
#    print obj
#    if len(obj):
#      msg().message("Open systems:")
#      for s in obj[0]:
#        if s.URL != "vasprun.xml":
#         msg().message("  "+s.URL)
#          self.addSystem(s)
#    if len(obj)>0:
#      msg().message("Loading applets:")
#      aa=obj[1]
#      for i in range(len(aa)-1,-1,-1):
#        a=aa[i]
#       msg().message("  "+a.name)
#        applets().activate(a)
#
#    msg().status("Setup %s loaded."%url)

    def loadSetupGen(self,url="setup.xml"):
        msg().step()
        try:
            dom=p4vasp.util.parseXMLfromURL(url)
        except:
            msg().error("Can not read %s"%url)
            return

        sp=SetupProfile()
        sp.frame=self
        msg().step()
        yield 1
        obj=sp.retrieve(dom.documentElement)
        sp.cleanReftables()
        msg().step()
        yield 1
        if len(obj):
            for s in obj[0]:
                if s.URL != "vasprun.xml":
                    msg().status("Open %s"%s.URL)
                    msg().step()
                    yield 1
                    self.addSystem(s)

        if len(obj)>0:
            msg().message("Loading applets:")
            yield 1
            aa=obj[1]
            for i in range(len(aa)-1,-1,-1):
                a=aa[i]
                msg().message("  "+a.name)
                msg().step()
                yield 1
                applets().activate(a)
#       if id(a.system) != id(getCurrentSystemPM()):
#         a.setSystem(getCurrentSystemPM())
        msg().step(0,1)
        msg().status("Setup %s loaded."%url)
    def load_system_selected(self,*arg):
        w=self.load_system_fileselection
        path=w.get_filename()
        if not path:
            msg().error("No file or directory was selected.")
            return
        # GTK3 may return a file URI rather than a local filesystem path.
        if path.startswith("file:"):
            path=urllib.parse.unquote(urllib.parse.urlparse(path).path)
        path=os.path.abspath(path)
        if not os.path.exists(path):
            msg().error("Selected path does not exist: %s"%path)
            return
        self.last_system_path=path
        try:
            systemlist().activate(getSystem(path))
            self.showOpenedStructure()
        except Exception as error:
            traceback.print_exc()
            msg().error("Can not load selected system: %s"%error)
        finally:
            w.hide()

    def openDroppedPathsByUser(self,paths):
        """Files dropped on the window by the user: open them and show the structure."""
        opened=self.openDroppedPaths(paths)
        if opened:
            self.showOpenedStructure()
        return opened

    def showOpenedStructure(self):
        """After the user opens a file from the AI chat page, show the structure (1.18.1, user request).

        The AI chat keeps its conversation; the AI chat button brings it back.
        """
        from p4vasp.applet.ChatContextApplet import ChatContextApplet
        if isinstance(self.embedded_applet,ChatContextApplet):
            self.openModelAction(None,'p4vasp.applet.StructureWindowApplet.StructureWindowApplet')

    def openDroppedPaths(self,paths):
        """Open files/folders dropped on the main window, like File > Open."""
        from p4vasp.dropped_paths import resolve,same_path
        opened=[]
        for dropped in paths:
            targets,problem=resolve(dropped)
            if problem:
                msg().error(problem)
                continue
            self.last_system_path=os.path.abspath(dropped)
            for target in targets:
                existing=None
                for s in systemlist():
                    try:
                        if s.URL and same_path(s.URL,target):
                            existing=s
                            break
                    except Exception:
                        pass
                try:
                    system=existing if existing is not None else getSystem(target)
                    if isinstance(system,PoscarSystemPM) and system.INITIAL_STRUCTURE is None:
                        raise ValueError("not a readable structure file")
                    systemlist().activate(system)
                    opened.append(target)
                except Exception as error:
                    traceback.print_exc()
                    msg().error("Can not load %s: %s"%(target,error))
        if opened:
            msg().status("Opened %s"%(opened[0] if len(opened)==1 else "%d dropped items"%len(opened)))
        return opened

    def save_system_selected(self,*arg):
        w=self.save_system_fileselection
        p=w.get_filename()
        self.last_system_path=p
        s=self.save_system_target
        if s is not None:
            if os.path.isdir(p):
                try:
    #       print p,"->",os.path.join(p,"POSCAR")
                    s.INITIAL_STRUCTURE.write(os.path.join(p,"POSCAR"))
                except:
                    msg().exception()
                    msg().error("Can not write POSCAR. Check the p4vasp.log for details.")
                try:
    #       print s.INCAR.toxml()
                    s.INCAR.write(os.path.join(p,"INCAR"))
                except:
                    msg().exception()
                    msg().error("Can not write INCAR. Check the p4vasp.log for details.")
                try:
                    f=open(os.path.join(p,"KPOINTS"),"w")
                    f.write(s.KPOINTS_TEXT)
                    f.close()
                except:
                    msg().exception()
                    msg().error("Can not write KPOINTS. Check the p4vasp.log for details.")
                try:
                    f=open(os.path.join(p,"DESCRIPTION"),"w")
                    d=s.DESCRIPTION
                    if d is None:
                        d=s.NAME
                    if d is None:
                        d="No description."
                    f.write(d)
                    f.close()
                except:
                    msg().exception()
                    msg().error("Can not write DESCRIPTION. Check the p4vasp.log for details.")

            else:
                try:
                    s.INITIAL_STRUCTURE.write(p)
                except:
                    msg().exception()
                    msg().error("Can not write POSCAR. Check the p4vasp.log for details.")
        else:
            msg().error("System is None, nothing to write.")
        w.hide()

    def show_load_system_fileselection(self,*arg):
        xml=p4vasp.util.loadGlade(self.gladefile,"load_system_fileselection")
        self.connect_signals(xml)
        self.load_system_fileselection=xml.get_widget("load_system_fileselection")
        self.load_system_fileselection.set_filename(self.last_system_path)
        self.load_system_fileselection.show()
    def show_save_system_fileselection(self,*arg, target=None):
        from p4vasp.applet.BuilderApplet import BuilderApplet
        current=getCurrentSystemPM()
        if target is None:
            target=current
        if target is current and isinstance(self.embedded_applet,BuilderApplet):
            if not self.embedded_applet.textview2struct():
                return
        self.save_system_target=target
        xml=p4vasp.util.loadGlade(self.gladefile,"save_system_fileselection")
        self.connect_signals(xml)
        self.save_system_fileselection=xml.get_widget("save_system_fileselection")
        path=self.last_system_path
        if path and os.path.isdir(path):
            self.save_system_fileselection.set_current_folder(path)
        elif path:
            self.save_system_fileselection.set_filename(path)
        self.save_system_fileselection.set_current_name("POSCAR")
        self.save_system_fileselection.show()
    def show_about_dialog(self,*arg):
        import p4vasp
        xml=p4vasp.util.loadGlade(self.gladefile,"about_dialog")
        self.connect_signals(xml)
        about=xml.get_widget("about_dialog")
        about_label=xml.get_widget("about_label")
        from p4vasp.about import about_markup
        from gi.repository import Pango
        from p4vasp.gtk3.file_dialogs import fit_dialog
        about_label.set_markup(about_markup(p4vasp))
        about_label.set_line_wrap(True)
        about_label.set_line_wrap_mode(Pango.WrapMode.WORD_CHAR)
        about_label.set_max_width_chars(64)
        about_label.set_selectable(True)
        about_label.set_xalign(0)
        about_label.set_justify(gtk.Justification.LEFT)
        for side in ('top','bottom','start','end'):
            getattr(about_label, 'set_margin_'+side)(12)
        # Windows package line with its ⓘ (suggested by wikidog; p4vasp.suggestions)
        from p4vasp.gtk3.suggestion_marks import badge
        mark=badge('windows_package')
        if mark is not None and not getattr(about,'_windows_line',None):
            line=gtk.Label(label='Windows package: a ZIP on the GitHub Releases page; About › Check for updates… updates it in one click.',xalign=0)
            line.set_line_wrap(True);line.set_max_width_chars(64)
            row=gtk.Box(spacing=2);row.set_margin_start(12);row.set_margin_end(12)
            row.pack_start(line,False,False,0);row.pack_start(mark,False,False,0)
            parent=about_label.get_parent()   # right under the About text, inside its scrolled view
            parent.remove(about_label)
            column=gtk.Box(orientation=gtk.Orientation.VERTICAL)
            column.pack_start(about_label,False,False,0);column.pack_start(row,False,False,0)
            parent.add(column);column.show_all()
            about._windows_line=row
        fit_dialog(about, None, 620, 520)

        about.show()
    def show_contact(self,label,contacts):
        from p4vasp.gtk3.community import open_contacts
        return open_contacts(self.root_window,label,contacts)

    def show_tutorial(self,*arg):
        from p4vasp.gtk3.community import open_tutorial
        return open_tutorial(self.root_window)

    def show_community_dialog(self,*arg):
        from p4vasp.gtk3.community import show_community
        return show_community(self.root_window)

    def show_acknowledgment_dialog(self,*arg):
        from p4vasp.gtk3.acknowledgment import show_acknowledgment
        show_acknowledgment(self.root_window)

    def show_license_dialog(self,*arg):
        xml=p4vasp.util.loadGlade(self.gladefile,"license_dialog")
        self.connect_signals(xml)
        about=xml.get_widget("license_dialog")
        about.show()

    def hide_widget(self,widget):
        widget.hide()

    def show_widget(self,widget):
        widget.show()


    def quitNow(self,x):
        gtk.main_quit()

    def initToolbarAppletButtons(self):
        for x in self.toolbar.get_children():
#      print "toolbar:",x.get_name()
            v=split(x.get_name())
            if len(v)==2:
                if v[0]=="astart":
                    # Bind the applet name and frame explicitly.  The old
                    # PyGTK user-data callback convention is unreliable in
                    # the GTK3 compatibility layer and caused toolbar
                    # buttons to appear clickable without doing anything.
                    applet_name=v[1]
                    x.connect(
                        "clicked",
                        lambda widget, name=applet_name, frame=self:
                            frame.openModelAction(widget,name) if name in frame.MODEL_ACTIONS
                            else startApplet(widget,name,frame,hosted_stm=name ==
                                             'p4vasp.applet.STMWindowControlApplet.STMWindowControlApplet'),
                    )

    def clearEmbeddedAppletBox(self,keep=None):
        for child in list(self.applet_box.get_children()):
            if child is keep:
                continue
            # Model side panels borrow the persistent model widget. Detach it
            # before removing their split pane, whose disposal destroys children.
            if self.model_owner is not None and self.model_owner._cairo_window is not None:
                model=self.model_owner._cairo_window.widget
                if model.get_parent() is child:
                    child.remove(model)
            # A previous destroy/reparent callback may already have detached
            # this child while it was in the snapshot above.
            if child in self.applet_box.get_children():
                try:
                    self.applet_box.remove(child)
                except ValueError:
                    pass

    def packEmbeddedAppletPanel(self,panel):
        parent=panel.get_parent()
        if parent is self.applet_box:
            self.clearEmbeddedAppletBox(panel)
            return
        if parent is not None:
            if hasattr(parent, "get_children") and panel in parent.get_children():
                try:
                    parent.remove(panel)
                except ValueError:
                    pass
        self.clearEmbeddedAppletBox(panel)
        self.applet_box.pack_start(panel,True,True,0)

    def openModelAction(self,widget,name):
        from p4vasp.applet.StructureWindowApplet import StructureWindowApplet

        action=self.MODEL_ACTIONS[name]
        previous=self.embedded_applet
        previous_view=previous.view if getattr(previous,'startup_preview',False) else None
        if self.model_owner is None or self.model_owner.swin is None:
            self.model_owner=StructureWindowApplet()
            self.model_owner.hosted=True
        owner=self.model_owner
        applets().activate(owner)
        viewer=owner._cairo_window
        if viewer._legacy_visible:
            viewer.return_to_cairo()
        if action=='build':
            if owner.sequencetype!=owner.INITIAL_SEQUENCE:
                owner.setSequenceType(owner.INITIAL_SEQUENCE)
        if previous_view is not None and previous_view.data and viewer.view.data:
            viewer.showCell(previous_view.show_cell)
            viewer.view.rotation=previous_view.rotation
            viewer.view.zoom=previous_view.zoom
            viewer.view.pan=previous_view.pan
            viewer.navigator.setPerspective(previous_view.perspective)
            viewer.view_tools.bond_toggle.set_active(previous_view.show_bonds)
            viewer.setRadiusFactor(previous_view.radius_factor)
            viewer.setBackground(*previous_view.background)
            viewer.setCellColor(*previous_view.cell_color)
            viewer.redraw()
        if action=='show':
            self.root_window.set_focus(None)
            model=viewer.widget
            parent=model.get_parent()
            if parent is not None and parent is not self.applet_box:
                parent.remove(model)
            if previous is not None and previous is not owner:
                previous.destroyApplet()
            self.packEmbeddedAppletPanel(model)
            viewer.show()
            self.embedded_applet=owner
            self.updateContextControls()
        else:
            startApplet(widget,name,self,model_owner=owner)

    def packAppletPanel(self,applet):
        from p4vasp.applet.MeasureApplet import MeasureApplet

        owner=getattr(applet,'model_owner',None)
        if owner is None or isinstance(applet,MeasureApplet):
            self.packEmbeddedAppletPanel(applet.panel)
            return
        Gtk=gtk.Gtk
        if applet.applet_ready and hasattr(applet,'compactHostedPanel'):
            applet.compactHostedPanel()
        viewer=owner._cairo_window
        model=viewer.widget
        for child in (model,applet.panel):
            if child.get_parent() is not None:
                child.get_parent().remove(child)
        split=Gtk.Paned(orientation=Gtk.Orientation.HORIZONTAL,wide_handle=True)
        scroll=Gtk.ScrolledWindow(min_content_width=240)
        scroll.set_policy(Gtk.PolicyType.NEVER,Gtk.PolicyType.AUTOMATIC)
        scroll.set_overlay_scrolling(False)
        scroll.add(applet.panel)
        split.pack1(model,resize=True,shrink=False)
        split.pack2(scroll,resize=True,shrink=False)
        split.set_position(max(250,int(self.applet_box.get_allocated_width()*.4)))
        self.packEmbeddedAppletPanel(split)
        scroll.show()
        split.show()
        if not viewer._legacy_visible:viewer.show()

    def createSystemListPanel(self,xml):
        # Open systems listed left of the panels, between toolbar and vbox1;
        # shown with two or more systems, beside the System dropdown.
        from p4vasp.gtk3.system_list import SystemListPanel
        row=xml.get_widget("hbox4")
        content=xml.get_widget("vbox1")
        if row is None or content is None:
            return
        self.system_list_panel=SystemListPanel(lambda system:systemlist().activate(system))
        paned=gtk.Paned(orientation=gtk.Orientation.HORIZONTAL)
        row.remove(content)
        paned.pack1(self.system_list_panel.widget,False,False)
        paned.pack2(content,True,False)
        paned.set_position(210)
        row.pack_start(paned,True,True,0)
        paned.show()
        self.system_list_paned=paned
        self.system_list_panel.update(systemlist(),getCurrentSystemPM())

    def updateContextControls(self):
        controls = self.xml.get_widget('table1')
        visible = getattr(self.embedded_applet, 'show_system_selection', True)
        if controls is not None:
            controls.set_no_show_all(not visible)
            controls.set_visible(visible)
        if self.system_list_panel is not None:
            self.system_list_panel.set_context_visible(visible)

    def showApplet(self,applet):
        if applet is self.model_owner:
            if not applet.applet_ready:
                applet.initUI()
                applet.applet_ready=1
                applet.setSystem(getCurrentSystemPM())
            return
        if applet.showmode in [applet.EMBEDDED_MODE,applet.EMBEDDED_ONLY_MODE] and self.embedded_applet is self.model_owner:
            self.embedded_applet=None
        if not applet.applet_ready:
            if applet.showmode in [applet.EMBEDDED_MODE,applet.EMBEDDED_ONLY_MODE]:
                if self.embedded_applet is not None:
                    self.embedded_applet.destroyApplet()
        #    self.addApplet(applet)
                panel=applet.createPanel()
        #      self.notebook.append_page(panel,gtk.Label(applet.name))
                if panel is None:
                    msg().confirm_error("Can not start applet %s"%applet.name)
                    return None
                self.packAppletPanel(applet)
                panel.show()
#       panel.realize()
        #      page=self.notebook.page_num(panel)
        #      self.notebook.set_current_page(page)
                applet.initUI()

                applet.show()
                self.embedded_applet=applet
                applet.applet_ready=1
                if id(applet.system) != id(getCurrentSystemPM()):
                    applet.setSystem(getCurrentSystemPM())
            else:
                panel=applet.createPanel()
                applet.setExternalMode()
                if panel is not None:
                    panel.show()
#          panel.realize()
        #      page=self.notebook.page_num(panel)
        #      self.notebook.set_current_page(page)
                applet.initUI()

                applet.show()
                applet.applet_ready=1
                if id(applet.system) != id(getCurrentSystemPM()):
                    applet.setSystem(getCurrentSystemPM())
        else:
            if applet.showmode in [applet.EMBEDDED_MODE,applet.EMBEDDED_ONLY_MODE] and applet.panel is not None:
                if self.embedded_applet is not None and id(self.embedded_applet) != id(applet):
                    self.embedded_applet.destroyApplet()
                self.packAppletPanel(applet)
                self.applet_box.show_all()
                self.embedded_applet=applet
            applet.show()
        self.updateContextControls()
        # Show normally opens an external native window. On the startup preview
        # only, replace the read-only canvas with its existing control panel too.
        from p4vasp.applet.StructureWindowApplet import StructureWindowApplet
        if (isinstance(applet,StructureWindowApplet)
                and getattr(self.embedded_applet,'startup_preview',False)
                and self.embedded_applet.panel is not None):
            startApplet(None,'p4vasp.applet.StructureWindowControlApplet.StructureWindowControlApplet',self)

    def quickCommit(self,*arg):
        import p4vasp.db as db
        s=getCurrentSystemPM()
        if s is not None:
            d=db.getDatabase()
            d.connect()
            for dd in d:
                if dd.getDefaultCommit():
                    dd.addUser()
                    dd.storePM(s)

    def reload_gen(self):
        # Show keeps its view, frame and selection (StructureWindowApplet.updateSeq
        # clamps the frame index); report new frames of the current system.
        current=getCurrentSystemPM()
        def frames(s):
            sequence=s.current("STRUCTURE_SEQUENCE_L") if s is not None else None
            return len(sequence) if sequence is not None else None
        before=frames(current)
        for s in systemlist():
            msg().status("Invalidating system %s"%str(s.NAME))
            s.release()
            s._structure_history=None   # the undo steps belonged to the structure read before
            yield 1
        for a in applets():
            msg().status("Notifying %s"%str(a.name))
            a.updateSystem()
            yield 1
        if current is not None:
            after=frames(current)
            more=""
            if before is not None and after is not None and after>before:
                more=p4vasp.i18n.tr(", %d new frames")%(after-before)
            structure=current.current("INITIAL_STRUCTURE")
            atoms=len(structure) if structure is not None else 0
            msg().status(p4vasp.i18n.tr("Reloaded %s (%d atoms%s)")%(str(current.current("URL") or current.NAME),atoms,more))
        else:
            msg().status("OK")

    def editedSystems(self):
        """Open systems whose initial structure has edits that reloading would discard."""
        edited=[]
        for s in systemlist():
            history=getattr(s,"_structure_history",None)
            if history is not None and history.undo:
                edited.append(s)
        return edited

    def confirmReload(self,edited):
        """Ask before reloading discards structure edits (as V2); True = reload."""
        names=", ".join(str(s.NAME) for s in edited)
        dialog=gtk.MessageDialog(transient_for=self.root_window,modal=True,
                                 message_type=gtk.MessageType.QUESTION,buttons=gtk.ButtonsType.NONE,
                                 text="Discard changes and reload?")
        dialog.format_secondary_text("The initial structure of %s has unsaved changes; reloading will discard them."%names)
        dialog.add_button("Cancel",gtk.ResponseType.CANCEL)
        dialog.add_button("Reload file",gtk.ResponseType.ACCEPT)
        dialog.set_default_response(gtk.ResponseType.CANCEL)
        self.reload_dialog=dialog
        response=dialog.run()
        dialog.destroy()
        self.reload_dialog=None
        return response==gtk.ResponseType.ACCEPT

    def on_reload_activate(self,*arg):
        edited=self.editedSystems()
        if edited and not self.confirmReload(edited):
            msg().status("OK")
            return
        schedule(self.reload_gen())
    def externalizeApplet(self,applet):
        if id(applet) == id(self.embedded_applet):
            self.embedded_applet=None
            self.updateContextControls()
    def embedApplet(self,applet):
        if not applet.applet_ready:
            self.showApplet(applet)
        if not applet.isEmbedded():
            panel=applet.panel
            if panel is None:
                msg().error("Can not embed applet %s"%applet.name)
                return None
            if self.embedded_applet is not None:
                self.embedded_applet.destroyApplet()
            self.packEmbeddedAppletPanel(panel)
            self.applet_box.show_all()
#      panel.show()
#      panel.realize()
            applet.show()
            self.embedded_applet=applet
            applet.applet_ready=1
        self.updateContextControls()


vbequeue=_cp4vasp.VisBackEventQueue_get()

def getSelectionFromVisStructureDrawer(d):
    s=p4vasp.Selection.Selection()
    for i in range(d.getSelectedCount()):
        a=d.getSelected(i)
#    print i,(a.atom,a.nx,a.ny,a.nz)
        s.append((a.atom,a.nx,a.ny,a.nz))
    return s

def idle_func():
    global vbequeue
    next(scheduler())
    selection_types=(cp4vasp.BE_SELECTED,cp4vasp.BE_DESELECTED)
    time.sleep(0.005)
    while vbequeue.current() is not None:
        c=vbequeue.current()
#    print c
#    print "vbe",c.type,c.index,c.nx,c.ny,c.nz

        from p4vasp.gtk3.gas_phase import handle_preview_event
        if handle_preview_event(c):
            vbequeue.pop()
            continue
        if c.type in selection_types:
            sd=c.getStructureDrawer()
            if sd is not None:
                sel=getSelectionFromVisStructureDrawer(sd)
    #      print "selected",sel.encodeSimple()
                p4vasp.Selection.selection().setSelection(sel)
                p4vasp.Selection.selection().notify(sd)
        elif c.type == cp4vasp.BE_ATOM_MOVE:
            from p4vasp.atom_movement import handle_event
            try:
                handle_event(c, applets())
            except Exception:
                msg().exception()
        elif c.type == cp4vasp.BE_WIN_CLOSE:
            w=c.getWindow()
            if w is not None:
                if w.this is not None:
                    try:
                        x=list(filter(lambda x,s=w.this:x.getWindowPtr()==s,applets()))[0]
                        if getattr(x,'hosted',False):
                            x._cairo_window.return_to_cairo()
                        else:
                            x.destroyApplet()
                    except:
                        msg().exception()
        elif c.type == cp4vasp.BE_WIN_ACTIVATE:
            w=c.getWindow()
            w.redraw()
            wp=w.this
#      print "ACTIVATE",wp
            if wp is not None:
                a=applets()
                for x in a:
                    p=x.getWindowPtr()
                    if p == wp:
#           print "activate",x
                        a.activate(x)
                        break

        vbequeue.pop()
    return True

def startApplet(widget,applet,frame,model_owner=None,hosted_stm=False):
#  print "start",applet
#  a=appletfactory().create(applet)
#  frame.showApplet(a)
#  applets().getActive(applet)
    try:
        a=applets().findActive(applet)
        if hosted_stm and a is not None and not a.hosted:
            a.destroyApplet()
            a=None
        if a is not None and a is frame.model_owner:
            from p4vasp.applet.StructureWindowApplet import StructureWindowApplet
            a=next((candidate for candidate in applets()
                    if isinstance(candidate,StructureWindowApplet) and not candidate.hosted),None)
        was_active=a is not None
        if a is None:
            a=applets().factory.create(applet)
        if a is None:
            raise RuntimeError("Applet is not registered: %s"%applet)
        if model_owner is not None:
            a.model_owner=model_owner
        if hosted_stm:
            a.hosted=True
        applets().activate(a)
        # New applets are shown by the repository append notification.
        # Existing applets need an explicit show to switch back to them.
        if was_active:
            frame.showApplet(a)
    except Exception as exc:
        traceback.print_exc()
        msg().error("Can not start applet %s (%s: %s)" %
                    (applet, type(exc).__name__, exc))

def init():
#  msg().message("p4vasp init:")
#  yield 1
    try:
        from p4vasp.gtk3 import theme
        theme.apply()
    except Exception:
        traceback.print_exc()
    frame=Frame()
#  msg().message("  frame constr.")
#  yield 1
    try:
        frame.init3d()
#    msg().message("  3d initialized")
        yield 1
    except:
        msg().error("Error initialising 3d visualisation.")
        if os.environ.get("P4VASP_INSTALL_PREVIEW") == "1":
            raise
        yield 1

    frame.createFrame()
    msg().status("Searching for applets")
    yield 1
    appletfactory().registerApplets()
    msg().status("Creating menu items")
    yield 1
    analysis={}
    for x in appletfactory().sortedvalues:
        m=x.Class.menupath
        if m is not None and len(m)==2 and m[0]=="Analysis":
            analysis[m[1]]=x.Class
        elif m is not None:
            msg().message("Add menu "+join(m,"::"))
            item=frame.getMenuItem(m)
            if m in (["Structure", "Measure"], ["Edit", "Builder"]):
                item.connect("activate",frame.openModelAction,x.Class.__module__+'.'+x.Class.__name__)
            else:
                item.connect("activate",startApplet,x.Class,frame)
    frame.buildAnalysisMenu(analysis)

    msg().status("Initializing toolbar buttons")
    yield 1
    frame.initToolbarAppletButtons()

    msg().status("Initializing selection applet")
    yield 1

    setAppletFrame(frame)

    frame.createHelpMenu()
    from p4vasp.gtk3.update_ui import install as install_updates
    install_updates(frame)   # About › Check for updates…, background check, Update item in the menu bar
#  frame.xml.get_widget("help_item").set_right_justified(1)
    frame.selection_applet=SelectionApplet(frame.selection_entry,frame.selection_set,frame.selection_none)
    applets().append(frame.selection_applet)
    frame.selection_applet.initUI()
    yield 1
    applets().notify_on_append.append(lambda x,y,f=frame.showApplet:f(y))
    for i in range(1,len(sys.argv)):
        s=sys.argv[i]
        msg().status("reading %s"%s)
        yield 1
        try:
            frame.addSystem(getSystem(s))
        except Exception as error:
            traceback.print_exc()
            msg().error("Can not load %s: %s"%(s,error))

    applets().activate(applets().factory.create("p4vasp.applet.StructurePreviewApplet.StructurePreviewApplet"))
    if os.path.isfile("setup.xml"):
        try:
            msg().status("loading setup")
            yield 1
            scheduleFirst(frame.loadSetupGen("setup.xml"))
            yield 1
            msg().status("setup loaded")
            yield 1
        except:
            pass

    # Explicit inputs/restored systems already define the startup context.
    # A directory without calculation output is a normal modeling session.
    if not len(systemlist()):
        if os.path.isfile("vasprun.xml"):
            msg().status("reading vasprun.xml")
            yield 1
            frame.addSystem(XMLSystemPM("vasprun.xml"))
        elif os.path.isfile("DOSCAR"):
            frame.addSystem(getSystem("DOSCAR"))
        else:
            empty = SetupPM()
            empty.add("URL", "")
            empty.add("PATH", os.getcwd())
            empty.INCAR["SYSTEM"] = "New structure"
            frame.addSystem(empty)
        yield 1

    msg().status("OK")
    msg().step(0,1)
    from p4vasp.gtk3.macos import present_startup
    present_startup(frame.root_window)
    if os.environ.get("P4VASP_INSTALL_PREVIEW") == "1":
        from p4vasp.gtk3.install_preview import ready
        ready()
    #  import traceback
    #  traceback.print_exc()
    #  print "Loading setup failed."


if os.environ.get("P4VASP_INSTALL_PREVIEW") == "1":
    from p4vasp.gtk3.install_preview import start
    start()

schedule(init())
gobject.idle_add(idle_func)
gtk.main()
os._exit(1 if os.environ.get("P4VASP_INSTALL_PREVIEW") == "1" else 0)
