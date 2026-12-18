#!/usr/bin/python3


print("p4vasp Diagnostics")
try:
  import os
except:
  print("""Can not import the os module.
This indicates a serious problem with your python instalation.
""")
  raise SystemExit
try:
  import os.path
except:
  print("""Can not import the os.path module.
This indicates a serious problem with your python instalation.
""")
  raise SystemExit
try:
  import sys
except:
  print("""Can not import the sys module.
This indicates a serious problem with your python instalation.
""")
  raise SystemExit
try:
  import traceback
except:
  print("""Can not import the traceback module.
This indicates a serious problem with your python instalation.
""")
  raise SystemExit
try:
  from string import *
except:
  print("""Can not import the string module.
This indicates a serious problem with your python instalation.
""")
  raise SystemExit

# Python 2 string-module functions this script was written with.
def join(seq, sep=" "):
  return sep.join(seq)
def split(text, sep=None):
  return text.split(sep)
def strip(text):
  return text.strip()
def lower(text):
  return text.lower()
def strfile(path):
  try:
    f=open(path,"r")
    s=f.read()
    f.close()
    return s
  except:
    return "???"

def sfile(path):
  return join(split(strip(strfile(path)),"\n"),"\n                ")

def strcmd(cmd):
  try:
    f=os.popen(cmd,"r")
    s=f.read()
    f.close()
    return s
  except:
    return "???"
def scmd(cmd):
  return join(split(strip(strcmd(cmd)),"\n"),"\n                ")


print()
print(("Python version:",join(split(sys.version,"\n"),"\n                ")))
print(("Platform:      ",sys.platform))
print(("Issue:         ",sfile("/etc/issue")))
print(("Hostname:      ",sfile("/proc/sys/kernel/hostname")))
print(("LINUX:         ",sfile("/proc/sys/kernel/ostype"),sfile("/proc/sys/kernel/osrelease")))

print()
print(("Executable:    ",sys.executable))
print()
print(("Module paths:  ",join(sys.path,      "\n                ")))
print()
print("Enviromental variables:")
for x in ["P4VASP_HOME","PYTHONPATH","PYTHONHOME"]:
  if x in os.environ:
    print(("%-14s= %s"%(x,os.environ[x])))
  else:
    print(("%-14s  not set"%(x)))



try:
  import gi
  gi.require_version("Gtk", "4.0")
  gi.require_version("Adw", "1")
  gi.require_foreign("cairo")
  from gi.repository import Adw, Gtk, Pango, PangoCairo
  import cairo
  print("GTK %s.%s.%s, libadwaita %s.%s.%s (PyGObject/Cairo)" % (
    Gtk.get_major_version(), Gtk.get_minor_version(), Gtk.get_micro_version(),
    Adw.get_major_version(), Adw.get_minor_version(), Adw.get_micro_version()))
  if (Gtk.get_major_version(), Gtk.get_minor_version()) < (4, 14) or \
     (Adw.get_major_version(), Adw.get_minor_version()) < (1, 5):
    print("p4vasp needs GTK >= 4.14 and libadwaita >= 1.5 (Ubuntu 24.04 or newer).")
except (ImportError, ValueError) as error:
  print("GTK4 / libadwaita GUI dependencies are missing: %s" % error)
  print("Ubuntu/Debian: install python3-gi python3-gi-cairo python3-cairo gir1.2-gtk-4.0 gir1.2-adw-1")
  print("macOS Homebrew: brew install gtk4 libadwaita pygobject3 py3cairo")
  raise SystemExit(1)
try:
  import OpenGL.GL
  print("PyOpenGL %s (OpenGL structure view)" % OpenGL.__version__)
except ImportError:
  print("PyOpenGL not installed: the structure view uses Cairo (slower for large structures)")

print()
s="/usr/include/python/Python.h"
if not os.path.exists(s):
  print(("Python.h was not found in",s))
else:
  print(("Python.h:      ",s))

try:
  from p4vasp import *
  print()
  print("p4vasp configuration info:")
  for x in ["p4vasp_home","name","version","release","build_date"]:
    try:
      val=eval(x)
      print(("%-14s= %s"%(x,str(val))))
    except NameError:
      print(("%-14s  not defined"%(x)))
except:
  print()
  print()
  print("""Can not import the p4vasp module.
The p4vasp seems not to be installed.
""")

try:
  import _cp4vasp
except:
  print("""Can not import _cp4vasp. Have you compiled and installed it ?
From the repository root, run: bash install/install.sh --build-only
""")
  s="/usr/include/python/Python.h"
  if not os.path.exists(s):
    print("""
You probably will not be able to compile, since Python.h is missing.
It is expected to be in %s.
Most likely you do not have the python development headders installed.
They are usually located in a package called python-devel (or something like that).
For the current Python 3 build requirements and interpreter selection,
see install/install.md and install/build-unix-py3.sh.
""")

try:
  import cp4vasp
except:
  print("""
Can not import cp4vasp, however the _cp4vasp can be imported.
I have no clue what is the problem...
Maybe the stack trace will help:
""")
  traceback.print_exc()
