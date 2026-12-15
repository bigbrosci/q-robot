"""Embedded initial-structure viewer sharing selection and scientific edit helpers."""
from collections import Counter
from p4vasp.applet.Applet import Applet
from p4vasp.gtk3 import Gtk
from p4vasp.gtk3.structure_view import StructureView, structure_data
from p4vasp.Selection import SelectionListener,selection


class StructurePreviewApplet(Applet,SelectionListener):
    menupath=None
    showmode=Applet.EMBEDDED_ONLY_MODE
    startup_preview=True

    def __init__(self):
        super().__init__()
        self.required=['INITIAL_STRUCTURE']
        self._source=None

    def createPanel(self,*,include_view_tools=True):
        self.panel=Gtk.Box(orientation=Gtk.Orientation.VERTICAL,spacing=5)
        self.view=StructureView(self);self.view.set_hexpand(True);self.view.set_vexpand(True)
        if include_view_tools:
            from p4vasp.gtk3.structure_window import PreviewViewControls
            self.view_tools=PreviewViewControls(self.view).createTools(promote=self.openShow)
            self.panel.pack_start(self.view_tools,False,False,0)
        self.panel.pack_start(self.view,True,True,0)
        self.summary=Gtk.Label(xalign=0);self.summary.set_margin_start(8)
        self.summary.set_margin_bottom(5);self.summary.set_line_wrap(True)
        self.panel.pack_start(self.summary,False,False,0)
        if type(self) is StructurePreviewApplet:  # the startup view, not the Show window
            self.view.welcome=self.draw_welcome
            self.view.connect('map',self.sync_welcome)
            self.view.connect('unmap',self.sync_welcome)
            self.view.connect('destroy',self.welcome_destroyed)
            self.view.connect('button-press-event',self.welcome_press)
            self.view.set_has_tooltip(True)
            self.view.connect('query-tooltip',self.welcome_tooltip)
            from p4vasp.gtk3 import daily_status
            self._daily=daily_status.current()
            if self._daily is not None:self._daily.listeners.append(self.view.queue_draw)
        self.panel.show_all()
        return self.panel

    # Welcome: logo and daily quote while nothing is loaded ---------------------------
    def draw_welcome(self,view,cr):
        from p4vasp.gtk3.welcome import draw_welcome
        daily=getattr(self,'_daily',None)
        if not hasattr(self,'_qr_codes'):
            from p4vasp.gtk3.community import welcome_qr_codes
            self._qr_codes=welcome_qr_codes()
        from p4vasp import suggestions
        draw_welcome(view,cr,daily.quote_body if daily else '',daily.quote_source if daily else '',
                     qr_codes=self._qr_codes,quote_mark=suggestions.marked('english_quotes'))

    def welcome_tooltip(self,view,x,y,keyboard,tooltip):
        """The ⓘ after the daily quote: who suggested English quotes (p4vasp.suggestions)."""
        box=getattr(view,'welcome_mark_box',None)
        if view.data or keyboard or not box:return False
        bx,by,bw,bh=box
        if not (bx<=x<=bx+bw and by<=y<=by+bh):return False
        from p4vasp import suggestions
        from p4vasp.i18n import tr
        tooltip.set_text(suggestions.tooltip('english_quotes',tr))
        return True

    def welcome_press(self,view,event):
        """A click on a welcome-screen QR code opens it enlarged (same viewer as the menu bar)."""
        if view.data or event.button!=1:return False
        for x,y,w,h,index in getattr(view,'welcome_qr_boxes',()):
            if x<=event.x<=x+w and y<=event.y<=y+h:
                from p4vasp.gtk3.community import open_contact
                toplevel=view.get_toplevel()
                open_contact(toplevel if toplevel.is_toplevel() else None,self._qr_codes[index]['title'])
                return True
        return False

    def welcome_showing(self):
        view=getattr(self,'view',None)
        return bool(view is not None and view.welcome is not None and view.data is None and view.get_mapped())

    def sync_welcome(self,*_):
        """The quote sits under the logo while the empty view is shown, otherwise in the footer."""
        daily=getattr(self,'_daily',None)
        if daily is not None:daily.set_in_footer(not self.welcome_showing())
        return False

    def welcome_destroyed(self,*_):
        daily=getattr(self,'_daily',None)
        if daily is not None:
            if self.view.queue_draw in daily.listeners:daily.listeners.remove(self.view.queue_draw)
            daily.set_in_footer(True)
        self._daily=None

    def openShow(self):
        from p4vasp.applet import getAppletFrame
        frame=getAppletFrame()
        if frame is not None and frame.embedded_applet is self:
            frame.openModelAction(None,'p4vasp.applet.StructureWindowApplet.StructureWindowApplet')
            return frame.model_owner

    def notifyAtomSelection(self,sel,origin):
        if self.panel is None:return
        self.view.queue_draw()
        if self.view.data:
            symbols=self.view.data['symbols']
            selected={}
            for index in sorted(set(sel.getAtoms())):
                if 0<=index<len(symbols):
                    selected.setdefault(symbols[index],[]).append(str(index))
            indices=' | '.join(f"{symbol}: {', '.join(atoms)}" for symbol,atoms in selected.items())
            self.summary.set_text('  '.join('%s: %d'%item for item in Counter(symbols).items())+
                                 '     Selected: '+(indices or '0'))

    def edit(self,operation,direction=None):
        from p4vasp.atom_movement import delete_selected,move_selected,rotate_selected,translate_selected
        from p4vasp.applet import applets
        from p4vasp import msg
        from p4vasp.structure_history import structure_edit
        if self.panel is None or self.system is None or self.view.data is None:return
        source=self.editable_source()
        if source is None:return
        indices=selection().getAtoms()
        try:
            with structure_edit(self.system,source):
                if operation=='delete':changed=delete_selected(source,indices,len(source))
                elif operation=='move':changed=move_selected(source,indices,direction)
                elif operation=='translate':changed=translate_selected(source,indices,direction)
                else:changed=rotate_selected(source,indices,direction) is not None
        except ValueError as error:
            msg().status(str(error));return
        if not changed:return
        if operation=='delete':selection().setSelection([]);selection().notify(self)
        for applet in list(applets()):
            if getattr(applet,'system',None) is self.system:applet.updateSystem()
        self.notifyAtomSelection(selection(),self)
        msg().status('Structure edited. Use File → Save to save the current structure.')

    def editable_source(self):
        source=self.system.INITIAL_STRUCTURE
        return source if source is self._source else None

    def display_source(self):
        return self.system.INITIAL_STRUCTURE

    def updateSystem(self,*_):
        if self.panel is None:return
        try:self.load_preview()
        finally:self.sync_welcome()

    def load_preview(self):
        self.view.cancel_drag()
        self.view.data=None;self.view.queue_draw()
        self.summary.set_text('' if self.view.welcome is not None else 'Open a structure to preview it here.')
        if self.system is None:return
        try:
            source=self.display_source()
            same=source is self._source
            camera=(self.view.rotation,self.view.pan,self.view.zoom,getattr(self.view,'center',None),getattr(self.view,'extent',None))
            if not same:
                selection().setSelection([]);selection().notify(self)
            self._source=source
            self.view.box=None;self.view.drag=None
            if source is None or not len(source):return
            self.view.set_data(structure_data(source))
            if same and camera[3] is not None:
                self.view.rotation,self.view.pan,self.view.zoom,self.view.center,self.view.extent=camera
            self.notifyAtomSelection(selection(),self)
        except (ValueError,TypeError,AttributeError,IndexError,ZeroDivisionError,OverflowError) as error:
            self.view.data=None;self.view.queue_draw()
            self.summary.set_text('Preview unavailable: '+str(error)+'. Use Show to inspect the structure.')
