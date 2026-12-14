"""Sidebar "AI chat": the AI assistant (since 1.3.0, as V2) and a summary of the current model to paste into a chat."""
from p4vasp.applet.Applet import Applet
from p4vasp.gtk3.chat_context import ChatContextPage


class ChatContextApplet(Applet):
    menupath=['Edit','AI chat']

    def __init__(self):
        super().__init__()
        self.name='AI chat';self.gladefile='chat_context.glade';self.gladename='applet_frame'
        self.page=None

    def initUI(self):
        from p4vasp.gtk3 import Gtk
        from p4vasp.gtk3.ai_assistant import AssistantPage
        self.page=ChatContextPage(self.capture)
        self.assistant=AssistantPage(self.folder)
        self.notebook=Gtk.Notebook()
        self.notebook.append_page(self.assistant,Gtk.Label(label='AI assistant'))
        self.notebook.append_page(self.page,Gtk.Label(label='Copy summary'))
        self.xml.get_widget('chat_context_host').pack_start(self.notebook,True,True,0)
        self.panel.show_all();self.capture()

    def updateSystem(self,*_):
        self.capture()
        if getattr(self,'assistant',None) is not None:
            self.assistant.refresh()

    def folder(self):
        """Calculation folder of the current system (the assistant's conversation)."""
        system=self.system
        if system is None:
            from p4vasp.SystemPM import getCurrentSystemPM
            system=getCurrentSystemPM()
        return str(system.PATH) if system is not None else None

    def capture(self):
        """Snapshot the system (or its current Show frame) and refresh the text."""
        if self.page is None:return
        from p4vasp.chat_context import capture_structure
        from p4vasp.applet.StructureWindowApplet import StructureWindowApplet
        from p4vasp.applet import applets
        system=self.system
        if system is None:
            from p4vasp.SystemPM import getCurrentSystemPM
            system=getCurrentSystemPM()
        try:
            viewer=applets().findActive(StructureWindowApplet)
            structure,source=capture_structure(system,viewer)
        except Exception as error:
            structure,source=None,'Cannot read the active system: %s'%error
        self.page.load(structure,source,(lambda:system.INCAR) if system is not None else None)
