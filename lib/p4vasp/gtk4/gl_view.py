"""OpenGL scene for the V2 structure view (Gtk.GLArea, PyOpenGL, core profile / GLES 3).

The StructureView owns the camera, selection and picking; this area only draws
spheres, sticks and the cell from p4vasp.gl_scene.scene_arrays(view), with the
same projection as the Cairo renderer, so picking and image export do not
depend on the renderer. Selection rings, the Shift box, the legend and the
info line are drawn on top by the view's Cairo overlay.

Spheres and sticks are screen-aligned impostors (one instanced quad each) that
shade like the Cairo sprites and write a per-pixel depth; constrained atoms get
their cross in the sphere shader, so nearer atoms hide it. 4× multisampling is
used when the driver offers it. Works with desktop GL 3.2+ core (macOS 4.1) and
OpenGL ES 3.0 (what GTK picks on Mesa/X11). Any failure is reported through
`failed(reason)`; the view then falls back to Cairo.
"""
import ctypes
import os

from p4vasp.gtk4 import Gdk, Gtk  # noqa: F401

GL = None
FAILURE = None  # reason GL cannot be used in this process (first failure wins)


def gl_missing():
    """Reason PyOpenGL cannot be imported, without importing it (None when present)."""
    import importlib.util
    if GL is not None:
        return None
    try:
        found = importlib.util.find_spec('OpenGL') is not None
    except (ImportError, ValueError):
        found = False
    return None if found else 'PyOpenGL is not installed'


def load_gl(context=None):
    """Import PyOpenGL once, for the platform of GTK's GL context; returns a reason on failure.

    PyOpenGL finds the current context through one platform API; GTK uses EGL on
    Wayland and (since 4.x) on X11, GLX only on older X11 setups, CGL on macOS
    and WGL on Windows.
    """
    global GL
    if GL is not None:
        return None
    kind = type(context).__name__ if context is not None else ''
    if 'EGL' in kind.upper() or 'WAYLAND' in kind.upper():
        os.environ.setdefault('PYOPENGL_PLATFORM', 'egl')
    elif 'GLX' in kind.upper():
        os.environ.setdefault('PYOPENGL_PLATFORM', 'glx')
    try:
        from OpenGL import GL as gl
    except Exception as error:  # ImportError, or a platform PyOpenGL cannot load
        return 'PyOpenGL: %s' % (str(error).splitlines()[0] if str(error) else type(error).__name__)
    GL = gl
    return None


COMMON = """
uniform vec2 u_size;
vec4 to_clip(vec2 p) { return vec4(p.x/u_size.x*2.0-1.0, 1.0-p.y/u_size.y*2.0, 0.0, 1.0); }
vec2 quad_corner() { return vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1)); }
"""

SHADE = """
uniform float u_zmax;
uniform float u_fog;
uniform float u_near;
uniform float u_span;
uniform vec3 u_fog_color;
vec3 shade(vec3 c, float a) { return a >= 0.0 ? mix(c, vec3(1.0), a) : mix(c, vec3(0.0), -a); }
vec3 fogged(vec3 c, float z) { return u_fog > 0.0 ? mix(c, u_fog_color, u_fog*clamp((u_near-z)/u_span, 0.0, 1.0)) : c; }
float frag_depth(float z) { return clamp(0.5-0.5*z/u_zmax, 0.0, 1.0); }
"""

BACKGROUND_VS = """
out float v_f;
void main() {
    vec2 c = vec2(float(gl_VertexID & 1), float(gl_VertexID >> 1))*2.0-1.0;
    v_f = (1.0-c.y)*0.5;
    gl_Position = vec4(c, 0.0, 1.0);
}
"""
BACKGROUND_FS = """
uniform vec3 u_top;
uniform vec3 u_bottom;
in float v_f;
out vec4 color;
void main() { color = vec4(mix(u_top, u_bottom, v_f), 1.0); }
"""

SPHERE_VS = COMMON + """
in vec4 a_sphere;   // sx, sy, z, radius_px
in vec4 a_color;    // r, g, b, constrained
in vec4 a_extra;    // radius_A
out vec2 v_uv;
out float v_rpx;
out float v_z;
out float v_ra;
out vec4 v_color;
void main() {
    float pad = a_sphere.w+2.0;
    vec2 corner = quad_corner()*2.0-1.0;
    v_uv = corner*pad/a_sphere.w;
    v_rpx = a_sphere.w;
    v_z = a_sphere.z;
    v_ra = a_extra.x;
    v_color = a_color;
    gl_Position = to_clip(a_sphere.xy+corner*pad);
}
"""
SPHERE_FS = SHADE + """
uniform int u_modern;
uniform vec4 u_outline;
in vec2 v_uv;
in float v_rpx;
in float v_z;
in float v_ra;
in vec4 v_color;
out vec4 color;
// Cairo two-circle radial gradient (start circle c0, r0 -> end circle c0+cd, r0+dr), extend PAD.
float gradient_t(vec2 p, vec2 c0, vec2 cd, float r0, float dr) {
    vec2 pd = p-c0;
    float a = dot(cd, cd)-dr*dr;
    float b = dot(pd, cd)+r0*dr;
    float c = dot(pd, pd)-r0*r0;
    return clamp((b-sqrt(max(b*b-a*c, 0.0)))/a, 0.0, 1.0);
}
void main() {
    float d = length(v_uv);
    float edge = (1.0-d)*v_rpx;   // px inside the silhouette
    if (edge < -0.5) discard;
    d = min(d, 1.0);
    vec3 base = fogged(v_color.rgb, v_z);
    vec3 c;
    if (u_modern == 1) {  // ModeRenderer.sphere_sprite
        float t = gradient_t(v_uv, vec2(-0.38, -0.42), vec2(0.26, 0.30), 0.02, 1.10);
        vec3 s0 = shade(base, 0.82), s1 = shade(base, 0.28), s3 = shade(base, -0.55);
        c = t < 0.22 ? mix(s0, s1, t/0.22) : (t < 0.62 ? mix(s1, base, (t-0.22)/0.40) : mix(base, s3, (t-0.62)/0.38));
        float lw = max(0.7, min(1.6, v_rpx*0.05));
        if ((1.0-d)*v_rpx < lw*0.5) c = mix(c, u_outline.rgb, u_outline.a);
    } else {  // classic gradient (user-chosen background)
        float t = gradient_t(v_uv, vec2(-0.3, -0.3), vec2(0.3, 0.3), 0.05, 0.95);
        vec3 s0 = min(vec3(1.0), base*0.6+0.4), s2 = base*0.45;
        c = t < 0.65 ? mix(s0, base, t/0.65) : mix(base, s2, (t-0.65)/0.35);
    }
    if (v_color.a > 0.5) {  // constrained: black-outlined white cross
        float w = max(0.8, min(2.0, v_rpx*0.14));
        vec2 p = v_uv*v_rpx;
        float size = v_rpx*0.48;
        if (abs(p.x) <= size+w && abs(p.y) <= size+w) {
            float line = min(abs(p.x-p.y), abs(p.x+p.y))*0.70710678;
            bool inside = abs(p.x) <= size && abs(p.y) <= size;
            if (line < w*0.5 && inside) c = vec3(1.0);
            else if (line < w && abs(p.x) <= size+w*0.7 && abs(p.y) <= size+w*0.7) c = vec3(0.08);
        }
    }
    color = vec4(c, clamp(edge+0.5, 0.0, 1.0));  // alpha to coverage smooths the silhouette
    gl_FragDepth = frag_depth(v_z+v_ra*sqrt(max(0.0, 1.0-d*d)));
}
"""

SEGMENT_VS = COMMON + """
in vec4 a_ends;    // ax, ay, bx, by
in vec4 a_depth;   // za, zb, half width px, radius A
in vec3 a_ca;
in vec3 a_cb;
out float v_t;
out float v_s;
out float v_z;
out float v_hw;
out float v_ra;
out vec3 v_ca;
out vec3 v_cb;
uniform float u_pad;
uniform float u_distance;  // perspective eye distance (Å), 0 when orthographic
void main() {
    vec2 a = a_ends.xy, b = a_ends.zw, d = b-a;
    float len = length(d);
    vec2 dir = len > 1e-6 ? d/len : vec2(1.0, 0.0);
    vec2 n = vec2(-dir.y, dir.x);
    if (n.x+n.y > 0.0) n = -n;  // +n toward the upper-left light, as ModeRenderer.draw_bond
    vec2 corner = quad_corner();
    float side = (corner.y*2.0-1.0)*(a_depth.z+u_pad);
    v_t = corner.x;
    v_s = side;
    float z = mix(a_depth.x, a_depth.y, corner.x);
    // Screen-space interpolation: in perspective 1/(distance - z) is linear on screen, z is not.
    v_z = u_distance > 0.0 ? 1.0/max(0.05*u_distance, u_distance-z) : z;
    v_hw = a_depth.z;
    v_ra = a_depth.w;
    v_ca = a_ca;
    v_cb = a_cb;
    gl_Position = to_clip(mix(a, b, corner.x)+n*side);
}
"""
SEGMENT_FS = SHADE + """
uniform int u_mode;       // 0 modern bond, 1 plain bond, 2 cell line
uniform vec4 u_outline;
uniform vec4 u_flat;      // plain bond / cell color
in float v_t;
in float v_s;
in float v_z;
in float v_hw;
in float v_ra;
in vec3 v_ca;
in vec3 v_cb;
uniform float u_distance;
out vec4 color;
void main() {
    float s = abs(v_s);
    float z = u_distance > 0.0 ? u_distance-1.0/v_z : v_z;
    if (u_mode == 2) {
        if (s > v_hw+0.5) discard;
        color = vec4(u_flat.rgb, u_flat.a*clamp(v_hw+0.5-s, 0.0, 1.0));
        gl_FragDepth = frag_depth(z);
        return;
    }
    if (u_mode == 1) {
        if (s > v_hw+0.5) discard;
        color = vec4(u_flat.rgb, clamp(v_hw+0.5-s, 0.0, 1.0));
    } else {
        if (s > v_hw+1.5) discard;
        vec3 base = fogged(v_t < 0.5 ? v_ca : v_cb, z);
        vec3 c = shade(base, -0.12);
        float width = 2.0*v_hw;
        if (width >= 4.0 && abs(v_s-0.22*width) < 0.5*max(0.8, 0.28*width)) c = mix(c, shade(base, 0.55), 0.55);
        if (s > v_hw) c = mix(c, u_outline.rgb, u_outline.a);
        color = vec4(c, clamp(v_hw+1.5-s, 0.0, 1.0));
    }
    float n = clamp(s/max(v_hw, 1e-3), 0.0, 1.0);
    gl_FragDepth = frag_depth(z+v_ra*sqrt(1.0-n*n));
}
"""

MESH_VS = COMMON + """
in vec3 a_pos;      // Cartesian Å, one cell
in vec3 a_normal;
in vec3 a_shift;    // lattice translation of the repeated cell (per instance)
uniform mat3 u_rot;
uniform vec3 u_center;
uniform vec2 u_pan;
uniform float u_factor;
uniform float u_distance;
uniform float u_point;
out vec3 v_normal;
out float v_z;
void main() {
    vec3 p = u_rot*(a_pos+a_shift-u_center);  // the Cairo projection (ModeRenderer.project)
    float s = u_factor;
    if (u_distance > 0.0) s *= u_distance/max(0.05*u_distance, u_distance-p.z);
    v_normal = u_rot*a_normal;
    v_z = p.z;
    gl_PointSize = u_point;
    gl_Position = to_clip(vec2(0.5*u_size.x+u_pan.x+s*p.x, 0.5*u_size.y-u_pan.y-s*p.y));
}
"""
MESH_FS = SHADE + """
uniform vec3 u_color;
in vec3 v_normal;
in float v_z;
out vec4 color;
void main() {
    vec3 n = normalize(v_normal);
    vec3 light = normalize(vec3(-0.4, 0.45, 0.8));
    float diffuse = abs(dot(n, light));  // both sides lit, as the 1.x surfaces
    float specular = pow(abs(dot(n, normalize(light+vec3(0.0, 0.0, 1.0)))), 40.0);
    color = vec4(fogged(u_color*(0.35+0.65*diffuse)+0.25*specular, v_z), 1.0);
    gl_FragDepth = frag_depth(v_z);
}
"""

ATTRIBUTES = {
    'sphere': (('a_sphere', 4), ('a_color', 4), ('a_extra', 4)),
    'segment': (('a_ends', 4), ('a_depth', 4), ('a_ca', 3), ('a_cb', 3)),
}


class GLStructureArea(Gtk.GLArea):
    """Draws view's scene; calls failed(reason) once if GL cannot be used."""

    def __init__(self, view, failed):
        super().__init__()
        self.view = view
        self.failed = failed
        self.ready = False
        self.programs = {}
        self.msaa = None   # (fbo, color rb, depth rb, width, height, samples)
        self.samples = 0
        self.set_hexpand(True)
        self.set_vexpand(True)
        self.set_has_depth_buffer(True)
        self.set_can_target(False)
        if hasattr(Gdk, 'GLAPI') and hasattr(self, 'set_allowed_apis'):
            self.set_allowed_apis(Gdk.GLAPI.GL | Gdk.GLAPI.GLES)
        self.connect('realize', self._realize)
        self.connect('unrealize', self._unrealize)
        self.connect('render', self._render)

    def _fail(self, reason):
        self.ready = False
        if self.failed is not None:
            failed, self.failed = self.failed, None
            failed(reason)

    # ---- setup ------------------------------------------------------------------------
    def _realize(self, area):
        self.make_current()
        error = self.get_error()
        if error is not None:
            self._fail(error.message)
            return
        problem = load_gl(self.get_context())
        if problem:
            self._fail(problem)
            return
        try:
            self._setup()
            self.ready = True
        except Exception as error:
            self._fail('%s: %s' % (type(error).__name__, str(error).splitlines()[0] if str(error) else ''))

    def _setup(self):
        es = self.get_context().get_use_es()
        header = '#version 300 es\nprecision highp float;\nprecision highp int;\n' if es else '#version 150\n'
        if not bool(GL.glDrawArraysInstanced) or not bool(GL.glVertexAttribDivisor):
            raise RuntimeError('instanced drawing is not available')
        self.programs['background'] = (self._program(header, BACKGROUND_VS, BACKGROUND_FS, ()), GL.glGenVertexArrays(1), None)
        for name, (vs, fs) in (('sphere', (SPHERE_VS, SPHERE_FS)), ('segment', (SEGMENT_VS, SEGMENT_FS))):
            attributes = ATTRIBUTES[name]
            program = self._program(header, vs, fs, [a for a, _ in attributes])
            vao = GL.glGenVertexArrays(1)
            vbo = GL.glGenBuffers(1)
            GL.glBindVertexArray(vao)
            GL.glBindBuffer(GL.GL_ARRAY_BUFFER, vbo)
            stride = 4*(16 if name == 'segment' else 12)
            offset = 0
            for location, (_, size) in enumerate(attributes):
                GL.glEnableVertexAttribArray(location)
                GL.glVertexAttribPointer(location, size, GL.GL_FLOAT, GL.GL_FALSE, stride, ctypes.c_void_p(offset))
                GL.glVertexAttribDivisor(location, 1)
                offset += 4*size
            GL.glBindVertexArray(0)
            self.programs[name] = (program, vao, vbo)
        # isosurface mesh: per-vertex position + normal, per-instance cell translation
        program = self._program(header, MESH_VS, MESH_FS, ['a_pos', 'a_normal', 'a_shift'])
        vao = GL.glGenVertexArrays(1)
        vertices, shifts = GL.glGenBuffers(2)
        self.programs['mesh'] = (program, vao, vertices)
        self.mesh_shifts = shifts
        self.mesh_uploaded = {}  # sign -> (key, vertex count, first vertex)
        self.es = es
        try:
            import numpy
            self.samples = min(4, int(numpy.asarray(GL.glGetIntegerv(GL.GL_MAX_SAMPLES)).ravel()[0]))
        except Exception:
            self.samples = 0

    @staticmethod
    def _program(header, vs, fs, attributes):
        program = GL.glCreateProgram()
        for kind, source in ((GL.GL_VERTEX_SHADER, vs), (GL.GL_FRAGMENT_SHADER, fs)):
            shader = GL.glCreateShader(kind)
            GL.glShaderSource(shader, header+source)
            GL.glCompileShader(shader)
            if not GL.glGetShaderiv(shader, GL.GL_COMPILE_STATUS):
                log = GL.glGetShaderInfoLog(shader)
                raise RuntimeError('shader: %s' % (log.decode(errors='replace') if isinstance(log, bytes) else log))
            GL.glAttachShader(program, shader)
            GL.glDeleteShader(shader)
        for location, name in enumerate(attributes):
            GL.glBindAttribLocation(program, location, name)
        GL.glLinkProgram(program)
        if not GL.glGetProgramiv(program, GL.GL_LINK_STATUS):
            log = GL.glGetProgramInfoLog(program)
            raise RuntimeError('link: %s' % (log.decode(errors='replace') if isinstance(log, bytes) else log))
        return program

    def _unrealize(self, area):
        if GL is None or not self.programs:
            return
        self.make_current()
        if self.get_error() is not None:
            return
        try:
            if getattr(self, 'mesh_shifts', None):
                GL.glDeleteBuffers(1, [self.mesh_shifts])
            for program, vao, vbo in self.programs.values():
                GL.glDeleteProgram(program)
                if vao is not None:
                    GL.glDeleteVertexArrays(1, [vao])
                if vbo is not None:
                    GL.glDeleteBuffers(1, [vbo])
            self._drop_msaa()
        except Exception:
            pass
        self.programs = {}
        self.ready = False

    def _drop_msaa(self):
        if self.msaa is not None:
            fbo, color, depth = self.msaa[:3]
            GL.glDeleteFramebuffers(1, [fbo])
            GL.glDeleteRenderbuffers(2, [color, depth])
            self.msaa = None

    def _msaa_target(self, width, height):
        """Bind a multisampled framebuffer of the area's size; False to draw directly."""
        if self.samples < 2:
            return False
        if self.msaa is None or self.msaa[3:5] != (width, height):
            self._drop_msaa()
            fbo = GL.glGenFramebuffers(1)
            color, depth = GL.glGenRenderbuffers(2)
            GL.glBindRenderbuffer(GL.GL_RENDERBUFFER, color)
            GL.glRenderbufferStorageMultisample(GL.GL_RENDERBUFFER, self.samples, GL.GL_RGBA8, width, height)
            GL.glBindRenderbuffer(GL.GL_RENDERBUFFER, depth)
            GL.glRenderbufferStorageMultisample(GL.GL_RENDERBUFFER, self.samples, GL.GL_DEPTH_COMPONENT24, width, height)
            GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, fbo)
            GL.glFramebufferRenderbuffer(GL.GL_FRAMEBUFFER, GL.GL_COLOR_ATTACHMENT0, GL.GL_RENDERBUFFER, color)
            GL.glFramebufferRenderbuffer(GL.GL_FRAMEBUFFER, GL.GL_DEPTH_ATTACHMENT, GL.GL_RENDERBUFFER, depth)
            if GL.glCheckFramebufferStatus(GL.GL_FRAMEBUFFER) != GL.GL_FRAMEBUFFER_COMPLETE:
                self.msaa = (fbo, color, depth, width, height)
                self._drop_msaa()
                self.samples = 0
                return False
            self.msaa = (fbo, color, depth, width, height)
        GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, self.msaa[0])
        return True

    # ---- drawing ----------------------------------------------------------------------
    def _render(self, area, context):
        if not self.ready:
            return True
        try:
            self._draw()
        except Exception as error:
            self._fail('%s: %s' % (type(error).__name__, str(error).splitlines()[0] if str(error) else ''))
        return True

    def _draw(self):
        import numpy
        from p4vasp.gl_scene import scene_arrays
        view = self.view
        scene = scene_arrays(view)
        width, height = view.get_allocated_width(), view.get_allocated_height()
        viewport = GL.glGetIntegerv(GL.GL_VIEWPORT)
        pw, ph = int(viewport[2]), int(viewport[3])
        target = int(numpy.asarray(GL.glGetIntegerv(GL.GL_DRAW_FRAMEBUFFER_BINDING)).ravel()[0])
        multisampled = self._msaa_target(pw, ph)
        GL.glViewport(0, 0, pw, ph)
        GL.glDisable(GL.GL_BLEND)
        GL.glClearColor(0., 0., 0., 1.)
        GL.glClear(GL.GL_COLOR_BUFFER_BIT | GL.GL_DEPTH_BUFFER_BIT)
        # background
        program, vao, _ = self.programs['background']
        GL.glUseProgram(program)
        top, bottom = scene['background']
        GL.glUniform3f(GL.glGetUniformLocation(program, 'u_top'), *top[:3])
        GL.glUniform3f(GL.glGetUniformLocation(program, 'u_bottom'), *bottom[:3])
        GL.glDisable(GL.GL_DEPTH_TEST)
        GL.glBindVertexArray(vao)
        GL.glDrawArrays(GL.GL_TRIANGLE_STRIP, 0, 4)
        GL.glEnable(GL.GL_DEPTH_TEST)
        GL.glDepthFunc(GL.GL_LESS)
        GL.glDepthMask(GL.GL_TRUE)
        # Impostor edges come from the shaders, which MSAA does not smooth: their alpha
        # becomes sample coverage. The framebuffer alpha stays 1 (GTK composites it).
        GL.glColorMask(GL.GL_TRUE, GL.GL_TRUE, GL.GL_TRUE, GL.GL_FALSE)
        if multisampled:
            GL.glEnable(GL.GL_SAMPLE_ALPHA_TO_COVERAGE)
        if len(scene['spheres']):
            program = self._use('sphere', scene, width, height)
            GL.glUniform1i(GL.glGetUniformLocation(program, 'u_modern'), 1 if scene['modern_scene'] else 0)
            GL.glUniform4f(GL.glGetUniformLocation(program, 'u_outline'), *scene['outline'])
            self._instances('sphere', scene['spheres'])
        if len(scene['bonds']):
            program = self._use('segment', scene, width, height)
            GL.glUniform1i(GL.glGetUniformLocation(program, 'u_mode'), 0 if scene['modern_bonds'] else 1)
            GL.glUniform4f(GL.glGetUniformLocation(program, 'u_outline'), *scene['outline'])
            GL.glUniform4f(GL.glGetUniformLocation(program, 'u_flat'), *scene['bond_color'][:3], 1.)
            GL.glUniform1f(GL.glGetUniformLocation(program, 'u_pad'), 2. if scene['modern_bonds'] else 1.)
            self._instances('segment', scene['bonds'])
        GL.glDisable(GL.GL_SAMPLE_ALPHA_TO_COVERAGE)
        if getattr(view, 'iso_mesh', None):
            self._draw_mesh(view, scene, width, height)
        if len(scene['cell']):
            program = self._use('segment', scene, width, height)
            GL.glUniform1i(GL.glGetUniformLocation(program, 'u_mode'), 2)
            GL.glUniform4f(GL.glGetUniformLocation(program, 'u_flat'), *scene['cell_color'])
            GL.glUniform1f(GL.glGetUniformLocation(program, 'u_pad'), 1.)
            GL.glEnable(GL.GL_BLEND)
            # keep the framebuffer opaque: GTK composites the area's alpha over the window
            GL.glBlendFunc(GL.GL_SRC_ALPHA, GL.GL_ONE_MINUS_SRC_ALPHA)
            GL.glDepthMask(GL.GL_FALSE)
            self._instances('segment', scene['cell'], 8)
            GL.glDepthMask(GL.GL_TRUE)
            GL.glDisable(GL.GL_BLEND)
        GL.glColorMask(GL.GL_TRUE, GL.GL_TRUE, GL.GL_TRUE, GL.GL_TRUE)
        GL.glBindVertexArray(0)
        GL.glUseProgram(0)
        if multisampled:
            GL.glBindFramebuffer(GL.GL_READ_FRAMEBUFFER, self.msaa[0])
            GL.glBindFramebuffer(GL.GL_DRAW_FRAMEBUFFER, target)
            GL.glBlitFramebuffer(0, 0, pw, ph, 0, 0, pw, ph, GL.GL_COLOR_BUFFER_BIT, GL.GL_NEAREST)
            GL.glBindFramebuffer(GL.GL_FRAMEBUFFER, target)

    def _draw_mesh(self, view, scene, width, height):
        """Isosurfaces (view.iso_mesh) in every displayed cell, with the view's projection."""
        import numpy
        mesh = view.iso_mesh
        program, vao, vbo = self.programs['mesh']
        key = mesh['key']
        if self.mesh_uploaded.get('key') != key:  # upload both signs once per mesh
            parts, first = [], 0
            self.mesh_uploaded = {'key': key}
            for sign in ('positive', 'negative'):
                surface = mesh.get(sign)
                if surface is None or not len(surface[0]):
                    continue
                positions, normals = surface
                parts.append(numpy.hstack([positions, normals]).astype(numpy.float32))
                self.mesh_uploaded[sign] = (first, len(positions))
                first += len(positions)
            data = numpy.ascontiguousarray(numpy.vstack(parts) if parts else numpy.zeros((0, 6), numpy.float32))
            GL.glBindVertexArray(vao)
            GL.glBindBuffer(GL.GL_ARRAY_BUFFER, vbo)
            GL.glBufferData(GL.GL_ARRAY_BUFFER, max(4, data.nbytes), data if data.nbytes else None, GL.GL_STATIC_DRAW)
            for location, offset in ((0, 0), (1, 12)):
                GL.glEnableVertexAttribArray(location)
                GL.glVertexAttribPointer(location, 3, GL.GL_FLOAT, GL.GL_FALSE, 24, ctypes.c_void_p(offset))
                GL.glVertexAttribDivisor(location, 0)
        shifts = numpy.ascontiguousarray(view.image_shifts(), dtype=numpy.float32).reshape(-1, 3)
        GL.glBindVertexArray(vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, self.mesh_shifts)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, shifts.nbytes, shifts, GL.GL_STREAM_DRAW)
        GL.glEnableVertexAttribArray(2)
        GL.glVertexAttribPointer(2, 3, GL.GL_FLOAT, GL.GL_FALSE, 12, ctypes.c_void_p(0))
        GL.glVertexAttribDivisor(2, 1)
        self._use('mesh', scene, width, height)
        location = lambda name: GL.glGetUniformLocation(program, name)  # noqa: E731
        GL.glUniformMatrix3fv(location('u_rot'), 1, GL.GL_FALSE,
                              numpy.ascontiguousarray(numpy.asarray(view.rotation, dtype=numpy.float32).T))
        GL.glUniform3f(location('u_center'), *[float(v) for v in view.center])
        GL.glUniform2f(location('u_pan'), float(view.pan[0]), float(view.pan[1]))
        GL.glUniform1f(location('u_factor'), float(view.projection_scale()))
        GL.glUniform1f(location('u_distance'), float(scene['distance']))
        points = mesh.get('points')
        GL.glUniform1f(location('u_point'), 2.)
        if points and not self.es:
            GL.glEnable(0x8642)  # GL_PROGRAM_POINT_SIZE (always on in GLES)
        for sign in ('positive', 'negative'):
            if sign not in self.mesh_uploaded:
                continue
            first, count = self.mesh_uploaded[sign]
            GL.glUniform3f(location('u_color'), *mesh['colors'][sign])
            GL.glDrawArraysInstanced(GL.GL_POINTS if points else GL.GL_TRIANGLES, first, count, len(shifts))

    def _use(self, name, scene, width, height):
        program = self.programs[name][0]
        GL.glUseProgram(program)
        location = GL.glGetUniformLocation
        GL.glUniform2f(location(program, 'u_size'), float(max(1, width)), float(max(1, height)))
        GL.glUniform1f(location(program, 'u_zmax'), float(scene['zmax']))
        GL.glUniform1f(location(program, 'u_fog'), float(scene['fog']))
        GL.glUniform1f(location(program, 'u_near'), float(scene['near']))
        GL.glUniform1f(location(program, 'u_span'), float(max(scene['span'], 1e-6)))
        GL.glUniform3f(location(program, 'u_fog_color'), *scene['fog_color'][:3])
        distance = location(program, 'u_distance')
        if distance >= 0:
            GL.glUniform1f(distance, float(scene['distance']))
        return program

    def _instances(self, name, data, columns=None):
        """Upload instance rows and draw one quad per row."""
        import numpy
        _, vao, vbo = self.programs[name]
        if columns is not None:  # cell rows are (K, 8): pad to the segment layout
            padded = numpy.zeros((len(data), 16), numpy.float32)
            padded[:, :columns] = data
            data = padded
        data = numpy.ascontiguousarray(data, dtype=numpy.float32)
        GL.glBindVertexArray(vao)
        GL.glBindBuffer(GL.GL_ARRAY_BUFFER, vbo)
        GL.glBufferData(GL.GL_ARRAY_BUFFER, data.nbytes, data, GL.GL_STREAM_DRAW)
        GL.glDrawArraysInstanced(GL.GL_TRIANGLE_STRIP, 0, 4, len(data))
