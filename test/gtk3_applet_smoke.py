"""Isolated applet startup; synthetic structure, empty DB only for explicit legacy SQL.

Run: python3 test/gtk3_applet_smoke.py p4vasp.applet.BuilderApplet.BuilderApplet
Requires GTK3/Cairo, a display, and the compiled cp4vasp extension.
"""
import os,sys,traceback,json
from pathlib import Path
root=Path(__file__).resolve().parents[1]
os.chdir(root);sys.path[:0]=[str(root/'lib'),str(root/'src')];os.environ['P4VASP_HOME']=str(root)
from p4vasp import gtk3 as gtk
from p4vasp.gtk3.glade import XML
class EmptyDatabase(list):
 def connect(self):pass
 def query(self,*args):return []
if sys.argv[1].endswith(('.CommitApplet','.LegacyDBApplet')):
 import p4vasp.db
 p4vasp.db.getDatabase=lambda:EmptyDatabase()
namespace={'__name__':'p4v_smoke'}
exec(compile(open('p4v.py').read().split('\nschedule(init())')[0],'p4v.py','exec'),namespace)
from p4vasp.applet import appletfactory,applets,setAppletFrame
from p4vasp.SystemPM import SetupPM,systemlist
system=SetupPM();system.INCAR['SYSTEM']='GTK3 smoke'
for key,value in {'PATH':'/tmp','URL':'/tmp/POSCAR','DESCRIPTION':'','KEYWORDS':'','DATE':(2026,1,1,0,0,0,0,1,-1),'FINAL_STRUCTURE':system.INITIAL_STRUCTURE,'STRUCTURE_SEQUENCE_L':[]}.items():system.add(key,value)
from io import StringIO
system.INITIAL_STRUCTURE.read(StringIO('H test\n1\n1 0 0\n0 1 0\n0 0 1\nH\n1\nDirect\n0 0 0\n'))
system.add('KPOINT_LIST',[])
systemlist().activate(system)
frame=namespace['Frame']();xml=XML('data/glade2/frame.glade','frame_box')
frame.xml=xml;frame.applet_box=xml.get_widget('applet_box');frame.toolbar=xml.get_widget('toolbar')
window=gtk.OffscreenWindow();window.add(xml.get_widget('frame_box'));window.show_all()
setAppletFrame(frame);appletfactory().registerApplets()
applets().notify_on_append.append(lambda repository,applet:frame.showApplet(applet))
import cp4vasp
cp4vasp.VisInit()
errors=[]
sys.excepthook=lambda *args:errors.append(''.join(traceback.format_exception(*args)))
name=sys.argv[1]
try:
 if name.endswith('SelectionApplet'):
  from p4vasp.applet.SelectionApplet import SelectionApplet
  applet=SelectionApplet(xml.get_widget('selection_entry'),xml.get_widget('selection_set'),xml.get_widget('selection_none'))
  applet.initUI()
 else:
  applet=appletfactory().create(name)
  applets().activate(applet)
  assert applet.applet_ready, "Applet did not finish initializing"
  if applet.showmode in (applet.EMBEDDED_MODE, applet.EMBEDDED_ONLY_MODE):
   assert applet.panel is not None and applet.panel.get_parent() is frame.applet_box
 for _ in range(10):
  while gtk.events_pending():gtk.main_iteration()
 if name.endswith('ModelsApplet.ModelsApplet'):
  assert applet.menupath is None
  assert xml.get_widget('astart p4vasp.applet.DBApplet.DBApplet') is None
  assert xml.get_widget('astart p4vasp.applet.ModelsApplet.ModelsApplet') is not None
  notebook=applet.notebook
  assert notebook.get_n_pages()==7 and notebook.get_current_page()==0
  assert not hasattr(applet,'element_table')
  for index, title in enumerate(('single atom','gas phase','bulk','surface','adsorption','NEB','AI pre-relax')):
   page=notebook.get_nth_page(index)
   assert notebook.get_tab_label_text(page)==title
   notebook.set_current_page(index)
   assert notebook.get_current_page()==index
   content=applet._page_contents.get(index,page)
   if index==3: assert applet.surface_page.result is None and not applet.surface_page.save_button.get_sensitive()
   elif index==2: assert applet.bulk_page.result is None and not applet.bulk_page.save_button.get_sensitive()
   elif index==4: assert not content.build_button.get_sensitive()
   elif index==5: assert applet.neb_page.result is None and not applet.neb_page.save_button.get_sensitive()
   elif index==6: assert applet.relax_page.result is None and not applet.relax_page.save_button.get_sensitive()
   elif index==1: assert hasattr(content,'refresh_button')
   else: assert len(page.buttons)==118 and page.symbol is None and not page.generate.get_sensitive()
  notebook.set_current_page(0)
 if name.endswith(('DBApplet.DBApplet', 'ModelsApplet.ModelsApplet')):
  database_paths=[entry.Class.menupath for entry in appletfactory().sortedvalues if entry.Class.menupath and entry.Class.menupath[0]=='Database']
  assert database_paths==[['Database','Databases'],['Database','Useful tools'],['Database','Useful links']]
  controls=xml.get_widget('table1')
  assert not controls.get_visible(), 'Database must hide System/Selection'
  window.set_size_request(900,640)
  window.show_all()
  assert not controls.get_visible(), 'show_all must not reveal Database context controls'
  for _ in range(20):
   while gtk.events_pending():gtk.main_iteration()
   import time;time.sleep(.01)
  capture='/tmp/p4vasp-models-no-context.png' if name.endswith('ModelsApplet.ModelsApplet') else '/tmp/p4vasp-database-no-context.png'
  window.get_pixbuf().savev(capture,'png',[],[])
  other=appletfactory().create('p4vasp.applet.BuilderApplet.BuilderApplet')
  frame.showApplet(other)
  assert controls.get_visible(), 'Switching back to editing must restore context controls'
 if errors:raise RuntimeError('\n'.join(errors))
 print('RESULT PASS',name,flush=True)
 result=0
except BaseException:
 traceback.print_exc();print('RESULT FAIL',name,flush=True)
 result=1
# Native FLTK thread cleanup is outside this isolated GTK panel smoke test.
os._exit(result)
