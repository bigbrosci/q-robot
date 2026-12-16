"""GTK/Cairo ball-and-stick mode preview, with interactive 3D projection.

This is a display copy, independent of the editable native structure window.
No calculation or mode normalization is performed by the renderer.
"""
import math
import time
import cairo
from p4vasp.gtk3 import Gtk, Gdk
from gi.repository import GLib
from p4vasp.periodic_preview import geometry, bonds
import gi
gi.require_version('PangoCairo', '1.0')
from gi.repository import Pango, PangoCairo
from p4vasp.viewer_theme import palette, mix, shade
from p4vasp.viewer_style import ball_radius, display_values, RADIUS_FACTOR, BOND_FACTOR, BOND_COLOR, BOND_RADIUS, CELL_LINE_WIDTH


def _multiply(a, b):
    return tuple(tuple(sum(a[i][k]*b[k][j] for k in range(3)) for j in range(3)) for i in range(3))


def _show_rotation(x, y, z=0.):
    # VisNavDrawer uses makerotmat4 (vecutils.cpp), stored column-major for
    # OpenGL. Keep its Euler composition/signs rather than substituting a
    # trackball: combined drags must behave like the native Show window.
    cx, sx = math.cos(x), math.sin(x)
    cy, sy = math.cos(y), math.sin(y)
    cz, sz = math.cos(z), math.sin(z)
    return ((cy*cz, sx*sy*cz+cx*sz, sx*sz-cx*sy*cz),
            (-sz*cy, cx*cz-sx*sy*sz, cx*sy*sz+sx*cz),
            (sy, -sx*cy, cx*cy))


class ModeView(Gtk.DrawingArea):
    def __init__(self):
        super().__init__()
        self.set_size_request(250,230)
        self.data=None;self.positions=[];self.bonds=[]
        self.hidden=set();self.constrained=set();self.background=(1.,1.,1.);self.cell_color=(0.,0.,0.)
        self.radius_factor=RADIUS_FACTOR;self.bond_factor=BOND_FACTOR;self.bond_color=BOND_COLOR;self.bond_radius=BOND_RADIUS
        self.repeat_limit=5;self.centered_images=False;self.wrap_positions=True
        self.perspective=False
        self.repeats=(1,1,1);self.show_cell=True;self.show_bonds=True;self.indices=[];self.offsets=[];self.cell_edges=[]
        self.rotation=_multiply(_show_rotation(.3,0),_show_rotation(0,-.4))
        self.pan=(0.,0.,0.);self.zoom=1.;self.default_zoom=1.;self.drag=None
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

    def set_data(self,data):
        self.data=data;self.positions=data['positions']
        self.constrained=set(data.get('constrained', ()))
        self.radii,self.colors=display_values(data['symbols'],data['radii'],data['colors'])
        self.ball_radii=[ball_radius(symbol,radius) for symbol,radius in zip(data['symbols'],self.radii)]
        self.set_repeats((1,1,1))
        self.zoom=self.default_zoom

    def set_repeats(self,repeats):
        indices,offsets,points,edges=geometry(self.data['positions'],self.data['cell'],repeats,max_repeat=self.repeat_limit,centered=self.centered_images,wrap=self.wrap_positions)
        self.repeats=tuple(repeats);self.indices=indices;self.offsets=offsets;self.cell_edges=edges
        self.bonds=bonds(points,[self.radii[i] for i in indices],self.bond_factor)
        self.fit(points);self.queue_draw()

    def fit(self,points=None):
        if points is None:points=self.display_positions()
        bounds=list(points)
        if self.show_cell:bounds.extend(point for edge in self.cell_edges for point in edge)
        low=[min(p[j] for p in bounds) for j in range(3)];high=[max(p[j] for p in bounds) for j in range(3)]
        self.center=[(a+b)/2 for a,b in zip(low,high)]
        self.extent=max(3.,math.sqrt(sum((b-a)**2 for a,b in zip(low,high)))+2.)
        self.zoom=1.;self.pan=(0.,0.,0.);self.drag=None

    def display_positions(self):
        return [[self.positions[i][j]+offset[j] for j in range(3)] for i,offset in zip(self.indices,self.offsets)]

    def set_cell_visible(self,visible):
        self.show_cell=bool(visible)
        if self.data:self.fit()
        self.queue_draw()

    def set_bonds_visible(self, visible):
        self.show_bonds = bool(visible)
        self.queue_draw()

    def set_positions(self,positions):
        self.positions=positions;self.queue_draw()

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
        x,y,button,mode,rotation,pan,zoom=self.drag
        dx,dy=event.x-x,event.y-y
        if mode in ('rotate','spin'):
            if mode=='rotate':
                delta=_show_rotation(-dy/100.,-dx/100.)
            else:
                cx,cy=self.get_allocated_width()/2.,self.get_allocated_height()/2.
                angle=math.atan2(event.y-cy,event.x-cx)-math.atan2(y-cy,x-cx)
                delta=_show_rotation(0.,0.,angle)
            self.rotation=_multiply(delta,rotation)
            self.pan=tuple(sum(delta[i][j]*pan[j] for j in range(3)) for i in range(3))
        elif mode=='pan':
            # Show: translation += delta/width/0.04, orthographic pixel scale
            # is 1/0.04. Preserve its width-based sensitivity for both axes.
            factor=625./max(1,self.get_allocated_width())
            self.pan=(pan[0]+factor*dx,pan[1]-factor*dy,pan[2])
        else:
            self.zoom=math.exp(max(math.log(.1),min(math.log(10.),math.log(zoom)+.005*dx)))
        self.queue_draw();return True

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

    def projection_scale(self):
        return min(self.get_allocated_width(),self.get_allocated_height())*.75/self.extent*self.zoom

    def perspective_distance(self):
        return self.extent * .85

    def depth_scale(self, depth):
        if not self.perspective:
            return 1.
        distance = self.perspective_distance()
        return distance / max(.05 * distance, distance - depth)

    def atom_radius(self, index):
        """Displayed sphere radius in Å."""
        return max(.15, self.ball_radii[index] * self.radius_factor)

    def atom_screen_radius(self, index, depth):
        radius = self.atom_radius(index)
        return max(2., self.projection_scale() * self.depth_scale(depth) * radius)

    def project(self,p):
        factor=self.projection_scale();r=self.rotation
        offset=[p[j]-self.center[j] for j in range(3)]
        x,y,z=[sum(r[i][j]*offset[j] for j in range(3)) for i in range(3)]
        factor *= self.depth_scale(z)
        return (self.get_allocated_width()/2+self.pan[0]+factor*x,
                self.get_allocated_height()/2-self.pan[1]-factor*y,z)

    def project_all(self,positions):
        """project() for many points at once (numpy when available)."""
        try:
            import numpy
        except ImportError:
            return [self.project(p) for p in positions]
        if not len(positions):
            return []
        factor=self.projection_scale()
        xyz=(numpy.asarray(positions,dtype=float)-numpy.asarray(self.center,dtype=float))@numpy.asarray(self.rotation,dtype=float).T
        if self.perspective:
            distance=self.perspective_distance()
            scale=factor*distance/numpy.maximum(.05*distance,distance-xyz[:,2])
        else:
            scale=factor
        sx=self.get_allocated_width()/2+self.pan[0]+scale*xyz[:,0]
        sy=self.get_allocated_height()/2-self.pan[1]-scale*xyz[:,1]
        return list(zip(sx.tolist(),sy.tolist(),xyz[:,2].tolist()))

    def extra_objects(self):
        return ()

    # Built-in defaults: while a view keeps these, the modern palette draws it.
    DEFAULT_BACKGROUND=(1.,1.,1.);DEFAULT_CELL_COLOR=(0.,0.,0.)

    def modern(self, attribute):
        """True while the user has not picked their own color for attribute."""
        default={'background':self.DEFAULT_BACKGROUND,'cell_color':self.DEFAULT_CELL_COLOR,'bond_color':BOND_COLOR}[attribute]
        return tuple(getattr(self,attribute))==tuple(default)

    FOG_LEVELS=12

    def interactive(self):
        """True while the user drags or has just scrolled: draw a lighter frame."""
        return (self.drag is not None or getattr(self,'atom_drag',None) is not None
                or time.monotonic()<getattr(self,'_fast_until',0.))

    def settle_soon(self,seconds=.18):
        """Draw light frames for a moment, then one full-quality frame."""
        self._fast_until=time.monotonic()+seconds
        if not getattr(self,'_settle_pending',False):
            self._settle_pending=True
            def settle():
                if time.monotonic()<self._fast_until:
                    return True
                self._settle_pending=False;self.queue_draw();return False
            GLib.timeout_add(int(seconds*1000)+20,settle)

    def shades(self,color,level,fog_color,fog):
        """(base, bond, highlight, sphere stops) for a color at a fog level, cached per frame."""
        key=(tuple(color[:3]),level)
        cached=self._shade_cache.get(key)
        if cached is None:
            base=mix(color[:3],fog_color,fog*level/(self.FOG_LEVELS-1)) if fog else tuple(color[:3])
            cached=(base,shade(base,-.12),shade(base,.55),shade(base,.82),shade(base,.28),shade(base,-.55))
            self._shade_cache[key]=cached
        return cached

    def sphere_sprite(self,cr,shades,radius,outline):
        """A cached, pre-shaded sphere image; stamping it is far cheaper than a gradient fill."""
        target=cr.get_target();sx,sy=target.get_device_scale()
        radius=round(radius*2*sx)/(2*sx)  # quantize to half a device pixel
        key=(shades[0],radius,outline,sx,type(target))  # never stamp an X11 sprite onto an image (or back)
        cache=self.__dict__.setdefault('_sprites',{})
        sprite=cache.get(key)
        if sprite is None:
            if len(cache)>600:cache.clear()
            pad=2;size=int(math.ceil(2*radius))+2*pad
            sprite=target.create_similar(cairo.CONTENT_COLOR_ALPHA,size,size)
            c=cairo.Context(sprite);x=y=size/2
            gradient=cairo.RadialGradient(x-radius*.38,y-radius*.42,radius*.02,x-radius*.12,y-radius*.12,radius*1.12)
            gradient.add_color_stop_rgb(0,*shades[3]);gradient.add_color_stop_rgb(.22,*shades[4])
            gradient.add_color_stop_rgb(.62,*shades[0]);gradient.add_color_stop_rgb(1,*shades[5])
            c.arc(x,y,radius,0,2*math.pi);c.set_source(gradient);c.fill_preserve()
            c.set_source_rgba(*outline);c.set_line_width(max(.7,min(1.6,radius*.05)));c.stroke()
            sprite=(sprite,size/2);cache[key]=sprite
        return sprite

    def paint_background(self,cr):
        if not self.modern('background'):
            cr.set_source_rgb(*self.background);cr.paint();return
        theme=palette();h=max(1,self.get_allocated_height())
        gradient=cairo.LinearGradient(0,0,0,h)
        gradient.add_color_stop_rgb(0,*theme['background_top'])
        gradient.add_color_stop_rgb(1,*theme['background_bottom'])
        cr.set_source(gradient);cr.paint()

    def background_rgb(self):
        """The color fog fades toward: the user's background, else the gradient's middle."""
        if not self.modern('background'):return tuple(self.background)
        theme=palette();return mix(theme['background_top'],theme['background_bottom'],.5)

    def text_layout(self,cr,text,size=11.,bold=False):
        layout=PangoCairo.create_layout(cr)
        from p4vasp.windows_text import ui_family
        font=Pango.FontDescription(ui_family('Sans'));font.set_absolute_size(size*Pango.SCALE)
        if bold:font.set_weight(Pango.Weight.BOLD)
        layout.set_font_description(font);layout.set_text(text,-1)
        return layout

    @staticmethod
    def rounded_rectangle(cr,x,y,w,h,r):
        r=min(r,w/2,h/2)
        cr.new_sub_path()
        cr.arc(x+w-r,y+r,r,-math.pi/2,0);cr.arc(x+w-r,y+h-r,r,0,math.pi/2)
        cr.arc(x+r,y+h-r,r,math.pi/2,math.pi);cr.arc(x+r,y+r,r,math.pi,1.5*math.pi)
        cr.close_path()

    def panel(self,cr,x,y,w,h):
        theme=palette()
        cr.new_path();self.rounded_rectangle(cr,x,y,w,h,8.)
        cr.set_source_rgba(*theme['panel']);cr.fill_preserve()
        cr.set_source_rgba(*theme['panel_border']);cr.set_line_width(1.);cr.stroke()

    def draw_info(self,cr,text):
        theme=palette();h=self.get_allocated_height()
        layout=self.text_layout(cr,text,10.5)
        tw,th=layout.get_pixel_size()
        x,y=10,h-th-18
        self.panel(cr,x,y,tw+16,th+8)
        cr.set_source_rgb(*theme['text']);cr.move_to(x+8,y+4);PangoCairo.show_layout(cr,layout)

    def legend_entries(self):
        """(symbol, color, count) of the displayed atoms, in order of appearance."""
        symbols=self.data.get('symbols',());order=[];counts={};colors={}
        for i in self.indices:
            if i in self.hidden or i>=len(symbols):continue
            symbol=str(symbols[i]).strip()
            if symbol not in counts:order.append(symbol);counts[symbol]=0;colors[symbol]=self.colors[i]
            counts[symbol]+=1
        return [(symbol,colors[symbol],counts[symbol]) for symbol in order]

    def draw_legend(self,cr):
        entries=self.legend_entries()
        if not entries or len(entries)>12:return
        theme=palette();layouts=[self.text_layout(cr,'%s %d'%(symbol,count),11.) for symbol,_,count in entries]
        dot=6.;gap=12.;pad=8.
        widths=[2*dot+6+layout.get_pixel_size()[0] for layout in layouts]
        th=max(layout.get_pixel_size()[1] for layout in layouts)
        total=sum(widths)+gap*(len(widths)-1)+2*pad
        if total>self.get_allocated_width()-20:return
        x,y=10.,10.;height=th+2*pad-4
        self.panel(cr,x,y,total,height)
        cx=x+pad;cy=y+height/2
        for (symbol,color,count),layout,width in zip(entries,layouts,widths):
            cr.new_path();cr.arc(cx+dot,cy,dot,0,2*math.pi)
            cr.set_source_rgb(*color[:3]);cr.fill_preserve()
            cr.set_source_rgba(*theme['outline']);cr.set_line_width(1.);cr.stroke()
            cr.set_source_rgb(*theme['text']);cr.move_to(cx+2*dot+6,cy-layout.get_pixel_size()[1]/2)
            PangoCairo.show_layout(cr,layout)
            cx+=width+gap

    def draw_bond(self,cr,a,b,width,shades_a,shades_b,outline,fast=False):
        """Two-tone stick: each half in its atom's color; outlined with a soft highlight
        when not interacting (the highlight only where the stick is wide enough to show it)."""
        (x0,y0),(x1,y1)=a[:2],b[:2]
        length=math.hypot(x1-x0,y1-y0)
        if length<1e-6:return
        mx,my=(x0+x1)/2,(y0+y1)/2
        if not fast:
            cr.set_source_rgba(*outline);cr.set_line_width(width+2.)
            cr.move_to(x0,y0);cr.line_to(x1,y1);cr.stroke()
        cr.set_line_width(width)
        same=shades_a is shades_b  # same element and fog level: one stroke
        if same:
            cr.set_source_rgb(*shades_a[1]);cr.move_to(x0,y0);cr.line_to(x1,y1);cr.stroke()
        else:
            cr.set_source_rgb(*shades_a[1]);cr.move_to(x0,y0);cr.line_to(mx,my);cr.stroke()
            cr.set_source_rgb(*shades_b[1]);cr.move_to(mx,my);cr.line_to(x1,y1);cr.stroke()
        if fast or width<4.:return
        # Highlight stripe toward the upper-left light, like the sphere shading.
        nx,ny=-(y1-y0)/length,(x1-x0)/length
        if nx+ny>0:nx,ny=-nx,-ny
        off=width*.22;stripe=max(.8,width*.28)
        cr.set_line_cap(cairo.LINE_CAP_ROUND);cr.set_line_width(stripe)
        if same:
            cr.set_source_rgba(*shades_a[2],.55);cr.move_to(x0+nx*off,y0+ny*off);cr.line_to(x1+nx*off,y1+ny*off);cr.stroke()
        else:
            cr.set_source_rgba(*shades_a[2],.55);cr.move_to(x0+nx*off,y0+ny*off);cr.line_to(mx+nx*off,my+ny*off);cr.stroke()
            cr.set_source_rgba(*shades_b[2],.55);cr.move_to(mx+nx*off,my+ny*off);cr.line_to(x1+nx*off,y1+ny*off);cr.stroke()
        cr.set_line_cap(cairo.LINE_CAP_BUTT)

    def on_draw(self,widget,cr):
        w=self.get_allocated_width();h=self.get_allocated_height()
        self.paint_background(cr)
        theme=palette()
        if not self.data:
            cr.set_source_rgb(*theme['text']);cr.move_to(18,35);cr.show_text('Open a frequency OUTCAR to preview modes.');return False
        factor=self.projection_scale();project=self.project
        positions=self.display_positions()
        points=self.project_all(positions)
        modern_bonds=self.modern('bond_color');modern_scene=self.modern('background')
        # Draw the lattice behind atoms/bonds so the frame cannot hide a mode.
        if self.show_cell:
            from p4vasp.general_settings import cell_line_width
            width=cell_line_width()   # Settings › General › Cell line width
            if self.modern('cell_color'):
                cr.set_source_rgba(*theme['cell']);cr.set_line_width(width)
                cr.set_line_cap(cairo.LINE_CAP_ROUND)
            else:
                cr.set_source_rgb(*self.cell_color);cr.set_line_width(width)
            for a,b in self.cell_edges:
                cr.move_to(*project(a)[:2]);cr.line_to(*project(b)[:2])
            cr.stroke();cr.set_line_cap(cairo.LINE_CAP_BUTT)
        # Depth cue: far atoms fade slightly toward the background (modern scene only).
        depths=[p[2] for i,p in enumerate(points) if self.indices[i] not in self.hidden]
        near,far=(max(depths),min(depths)) if depths else (0.,0.)
        span=near-far;fog_color=self.background_rgb()
        fog=theme['fog'] if modern_scene and span>1e-6 else 0.
        self._shade_cache={};fast=self.interactive();top=self.FOG_LEVELS-1
        pixel=cr.get_target().get_device_scale()[0] or 1.
        def shades_at(color,depth):
            level=int(round(top*(near-depth)/span)) if fog else 0
            return self.shades(color,level,fog_color,fog)
        objects = []
        if self.show_bonds:
            visible=[(i,j) for i,j in self.bonds
                     if self.indices[i] not in self.hidden and self.indices[j] not in self.hidden]
            # Full-length sticks (as before): at the default sphere size short bonds
            # would otherwise vanish inside their spheres and Show bonds would seem broken.
            objects.extend(((points[i][2]+points[j][2])/2, 'bond', (i,j)) for i,j in visible)
        objects.extend((p[2],'atom',i) for i,p in enumerate(points) if self.indices[i] not in self.hidden)
        objects.extend(self.extra_objects())
        for _,kind,item in sorted(objects,key=lambda obj:obj[0]):
            if kind=='surface':
                vertices,gray=item
                cr.set_source_rgb(gray,gray,gray)
                cr.move_to(*vertices[0][:2])
                cr.line_to(*vertices[1][:2])
                cr.line_to(*vertices[2][:2])
                cr.close_path()
                cr.fill()
            elif kind=='bond':
                i,j=item
                depth = (points[i][2]+points[j][2])/2
                width=.7*max(2.,factor*self.depth_scale(depth)*2*self.bond_radius)
                if modern_bonds:
                    self.draw_bond(cr,points[i],points[j],width,
                                   shades_at(self.colors[self.indices[i]],depth),shades_at(self.colors[self.indices[j]],depth),
                                   theme['outline'],fast)
                else:
                    cr.set_source_rgb(*self.bond_color)
                    cr.set_line_width(width)
                    cr.move_to(*points[i][:2]);cr.line_to(*points[j][:2]);cr.stroke()
            else:
                index=self.indices[item]
                x,y,depth=points[item];radius=self.atom_screen_radius(index, depth)
                shades=shades_at(self.colors[index],depth)
                red,green,blue=shades[0]
                if modern_scene:
                    sprite,half=self.sphere_sprite(cr,shades,radius,theme['outline'])
                    # Whole device pixels keep the stamped sphere crisp.
                    left,top_=round((x-half)*pixel)/pixel,round((y-half)*pixel)/pixel
                    cr.set_source_surface(sprite,left,top_)
                    cr.new_path();cr.rectangle(left,top_,2*half,2*half);cr.fill()
                else:
                    gradient=cairo.RadialGradient(x-radius*.3,y-radius*.3,radius*.05,x,y,radius)
                    gradient.add_color_stop_rgb(0,min(1,red*.6+.4),min(1,green*.6+.4),min(1,blue*.6+.4))
                    gradient.add_color_stop_rgb(.65,red,green,blue)
                    gradient.add_color_stop_rgb(1,red*.45,green*.45,blue*.45)
                    cr.set_source(gradient);cr.arc(x,y,radius,0,2*math.pi);cr.fill()
                if index in self.constrained:
                    # Paint with the sphere so foreground atoms occlude the mark.
                    size=radius*.48
                    width=max(.8,min(2.,radius*.14))
                    cr.move_to(x-size,y-size);cr.line_to(x+size,y+size)
                    cr.move_to(x-size,y+size);cr.line_to(x+size,y-size)
                    cr.set_source_rgb(.08,.08,.08);cr.set_line_width(width*2);cr.stroke_preserve()
                    cr.set_source_rgb(1.,1.,1.);cr.set_line_width(width);cr.stroke()
        info='%d atoms | %d displayed | %d x %d x %d'%(len(self.positions),len(points),*self.repeats)
        if modern_scene:
            if getattr(self,'show_legend',True):self.draw_legend(cr)
            self.draw_info(cr,info)
        else:
            cr.set_source_rgb(.3,.3,.3);cr.move_to(10,h-12)
            cr.show_text(info)
        return False
