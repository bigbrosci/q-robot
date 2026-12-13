"""GTK3 ball-and-stick mode preview, with interactive 3D projection.

This is a display copy, independent of the editable native structure window.
Drawing lives in p4vasp.mode_render (shared with the V2 GTK4 view); this class
adds the GTK3 widget and its mouse events.
"""
import math
from p4vasp.gtk3 import Gtk, Gdk
from p4vasp.mode_render import ModeRenderer, _multiply, _show_rotation  # noqa: F401  (re-exported)


class ModeView(ModeRenderer, Gtk.DrawingArea):
    def __init__(self):
        super().__init__()
        self.set_size_request(250,230)
        self.init_view_state()
        # Mouse and keyboard help is on the sidebar Help page, not a tooltip over
        # the view (a view-wide tooltip popped up whenever the pointer rested on it).
        self.add_events(Gdk.EventMask.BUTTON_PRESS_MASK|Gdk.EventMask.BUTTON_RELEASE_MASK|
                        Gdk.EventMask.POINTER_MOTION_MASK|Gdk.EventMask.SCROLL_MASK|Gdk.EventMask.SMOOTH_SCROLL_MASK)
        self.connect('draw',self.on_draw)
        self.connect('button-press-event',self.press)
        self.connect('button-release-event',self.release)
        self.connect('grab-broken-event',self.cancel_drag)
        self.connect('motion-notify-event',self.motion)
        self.connect('scroll-event',self.scroll)

    def press(self,widget,event):
        if not self.data or event.button not in (1,2,3):return False
        # Shift+left is selection in Show, never camera rotation. This preview
        # has no editing/selection tool, so leave that gesture unassigned.
        if event.button==1 and event.state&Gdk.ModifierType.SHIFT_MASK:return False
        mode='spin' if event.button==1 and event.state&Gdk.ModifierType.CONTROL_MASK else {1:'rotate',2:'pan',3:'zoom'}[event.button]
        self.drag=(event.x,event.y,event.button,mode,self.rotation,self.pan,self.zoom)
        return True

    def motion(self,widget,event):
        if self.drag is None:return False
        self.drag_update(event.x,event.y);return True

    def release(self,widget,event):
        if self.drag is None or event.button!=self.drag[2]:return False
        self.motion(widget,event);self.drag=None
        return True

    def cancel_drag(self,*args):
        self.drag=None
        return False

    def scroll(self,widget,event):
        if event.direction==Gdk.ScrollDirection.UP:amount=-1.
        elif event.direction==Gdk.ScrollDirection.DOWN:amount=1.
        elif event.direction==Gdk.ScrollDirection.SMOOTH:
            success,dx,amount=event.get_scroll_deltas()
            if not success or not amount:return False
        else:return False
        self.zoom=math.exp(max(math.log(.1),min(math.log(10.),math.log(self.zoom)-amount*math.log(1.12))))
        self.settle_soon();self.queue_draw();return True
