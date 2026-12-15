"""Draw the classic-style (original p4vasp look) sidebar pictures that p4vasp never had:
ai_i.png (AI chat) and help_i.png (Help), 32x32, from a 128x128 cairo drawing.
Usage: python tools/make_classic_icons.py data/glade2   (needs pycairo and Pillow)
"""
import cairo, math, sys
from PIL import Image
S=128
def surface():
    s=cairo.ImageSurface(cairo.FORMAT_ARGB32,S,S); return s,cairo.Context(s)
def save(s,path):
    s.write_to_png(path+'.big.png')
    Image.open(path+'.big.png').resize((32,32),Image.LANCZOS).save(path)
def glossy_ball(cr,cx,cy,r,dark,light):
    g=cairo.RadialGradient(cx-r*.35,cy-r*.4,r*.1,cx,cy,r)
    g.add_color_stop_rgb(0,*light); g.add_color_stop_rgb(1,*dark)
    cr.arc(cx,cy,r,0,2*math.pi); cr.set_source(g); cr.fill_preserve()
    cr.set_source_rgb(*[c*.55 for c in dark]); cr.set_line_width(3); cr.stroke()
    h=cairo.RadialGradient(cx-r*.3,cy-r*.5,0,cx-r*.3,cy-r*.5,r*.55)
    h.add_color_stop_rgba(0,1,1,1,.85); h.add_color_stop_rgba(1,1,1,1,0)
    cr.arc(cx,cy,r,0,2*math.pi); cr.set_source(h); cr.fill()
def text(cr,t,cx,cy,size,rgb,outline=None):
    cr.select_font_face('Sans',cairo.FONT_SLANT_NORMAL,cairo.FONT_WEIGHT_BOLD); cr.set_font_size(size)
    e=cr.text_extents(t); cr.move_to(cx-e.width/2-e.x_bearing,cy-e.height/2-e.y_bearing)
    cr.text_path(t)
    if outline: cr.set_source_rgb(*outline); cr.set_line_width(6); cr.stroke_preserve()
    cr.set_source_rgb(*rgb); cr.fill()
out=sys.argv[1]
# Help: glossy blue ball with a white question mark (sister of the e- ball).
s,cr=surface()
glossy_ball(cr,64,64,56,(.08,.25,.70),(.55,.80,1.0))
text(cr,'?',66,68,84,(1,1,1),outline=(.05,.15,.45))
save(s,out+'/help_i.png')
# AI chat: white speech bubble, black outline, glossy blue "AI", small orange spark.
s,cr=surface()
cr.new_path()
x0,y0,x1,y1,r=8,14,120,92,18
cr.arc(x1-r,y0+r,r,-math.pi/2,0); cr.arc(x1-r,y1-r,r,0,math.pi/2)
cr.line_to(52,y1); cr.line_to(26,120); cr.line_to(34,y1)
cr.arc(x0+r,y1-r,r,math.pi/2,math.pi); cr.arc(x0+r,y0+r,r,math.pi,1.5*math.pi); cr.close_path()
g=cairo.LinearGradient(0,y0,0,y1); g.add_color_stop_rgb(0,1,1,1); g.add_color_stop_rgb(1,.80,.86,.95)
cr.set_source(g); cr.fill_preserve(); cr.set_source_rgb(.1,.1,.15); cr.set_line_width(5); cr.stroke()
cr.select_font_face('Sans',cairo.FONT_SLANT_NORMAL,cairo.FONT_WEIGHT_BOLD); cr.set_font_size(62)
t='AI'; e=cr.text_extents(t); cr.move_to(64-e.width/2-e.x_bearing,53-e.height/2-e.y_bearing); cr.text_path(t)
tg=cairo.LinearGradient(0,25,0,82); tg.add_color_stop_rgb(0,.35,.65,1); tg.add_color_stop_rgb(1,.05,.20,.65)
cr.set_source(tg); cr.fill_preserve(); cr.set_source_rgb(.03,.10,.35); cr.set_line_width(2.5); cr.stroke()
# spark (four-point star) top-right, orange like the crane's ball
cx,cy,R=108,16,15
cr.move_to(cx,cy-R)
for k in range(1,8):
    a=-math.pi/2+k*math.pi/4; rr=R if k%2==0 else R*.32
    cr.line_to(cx+rr*math.cos(a),cy+rr*math.sin(a))
cr.close_path(); sg=cairo.RadialGradient(cx,cy,0,cx,cy,R); sg.add_color_stop_rgb(0,1,.95,.5); sg.add_color_stop_rgb(1,.95,.45,.05)
cr.set_source(sg); cr.fill_preserve(); cr.set_source_rgb(.55,.25,0); cr.set_line_width(2); cr.stroke()
save(s,out+'/ai_i.png')
