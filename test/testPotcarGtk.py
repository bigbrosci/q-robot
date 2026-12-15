"""Real GTK generator/menu and element-default editing with synthetic potentials."""
import os
from pathlib import Path
import sys
import tempfile
import time
import traceback
from unittest.mock import patch
import cairo
from p4vasp import scheduler
from p4vasp.gtk3 import Gtk
from p4vasp.resource_data import ResourceStore
from p4vasp.gtk3.element_table import ElementTable
from p4vasp.potcar import settings, preferred
from p4vasp.applet import getAppletFrame
from testPotcar import fake, POSCAR, ROOT


def pump(seconds=.2):
    deadline=time.monotonic()+seconds
    while time.monotonic()<deadline:
        next(scheduler())
        for _ in range(30):
            if not Gtk.events_pending(): break
            Gtk.main_iteration_do(False)
        time.sleep(.005)


def main():
    assert Gtk.init_check()[0]
    errors=[]; sys.excepthook=lambda *args: errors.append(''.join(traceback.format_exception(*args)))
    with tempfile.TemporaryDirectory() as temporary:
        folder=Path(temporary); os.chdir(folder)
        library=folder/'potcars'/'PBE.64'
        for name in ('Cu','Cu_pv','Cu_sv','Cu_GW','Cu_pv_GW','Cu_h','O'):fake(library,name)
        source=folder/'POSCAR';source.write_text(POSCAR)
        store=ResourceStore(ROOT,folder/'backups',folder/'profile')
        with patch('p4vasp.potcar.library_root',return_value=folder/'potcars'), \
             patch('p4vasp.gtk3.potcar.ResourceStore',return_value=store):
            sys.argv=['p4v.py',str(source)]
            ns={'__name__':'potcar_gui_test'}
            exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0],str(ROOT/'p4v.py'),'exec'),ns)
            ns['schedule'](ns['init']());pump(1)
            frame=getAppletFrame();parent=frame.root_window;parent.resize(1000,700);pump()
            file_menu=frame.getMenuItem(['File']).get_submenu()
            assert not any('Generate POTCAR' in (w.get_label() or '') for w in file_menu.get_children())
            from p4vasp.gtk3.potcar import PotcarDialog, PotcarSummary
            def tool(tools):
                return next(item for row in tools.get_children() for item in row.get_children() if item.get_name()=='potcar_button')
            elsewhere=folder/'elsewhere';elsewhere.mkdir();os.chdir(elsewhere)
            preview=frame.embedded_applet
            assert [item.get_name() for row in preview.view_tools.get_children() for item in row.get_children()][-1]=='potcar_button'
            tool(preview.view_tools).emit('clicked');pump()
            summary=next(w for w in Gtk.Window.list_toplevels() if isinstance(w,PotcarSummary))
            assert summary.result['output']==folder/'POTCAR'
            assert summary.result['electrons']==18 and len(summary.result['records'])==3
            assert all(cell.get_selectable() for cell in summary.table.get_children())
            assert not (elsewhere/'POTCAR').exists()
            expected=b''.join((library/n/'POTCAR').read_bytes() for n in ('Cu_pv','O','Cu_pv'))
            assert (folder/'POTCAR').read_bytes()==expected
            stamp=(folder/'POTCAR').stat().st_mtime_ns
            summary.present();pump()
            for _ in range(20):
                if summary.get_allocated_height()<650:break
                pump(.1)
            if summary.get_allocated_height()>=650:
                def sizes(widget, depth=0):
                    rows=[(depth,type(widget).__name__,widget.get_allocated_width(),widget.get_allocated_height(),tuple(widget.get_preferred_height()))]
                    if depth<4 and isinstance(widget,Gtk.Container):
                        for child in widget.get_children(): rows+=sizes(child,depth+1)
                    return rows
                raise AssertionError(sizes(summary))
            shot=cairo.ImageSurface(cairo.FORMAT_ARGB32,summary.get_allocated_width(),summary.get_allocated_height())
            summary.draw(cairo.Context(shot));shot.write_to_png('/tmp/p4vasp-potcar-summary.png')
            summary.response(Gtk.ResponseType.CLOSE)
            tool(preview.view_tools).emit('clicked');pump()
            assert (folder/'POTCAR').stat().st_mtime_ns==stamp
            summary=next(w for w in Gtk.Window.list_toplevels() if isinstance(w,PotcarSummary))
            summary.response(Gtk.ResponseType.CLOSE);(folder/'POTCAR').unlink()
            frame.xml.get_widget('astart p4vasp.applet.IncarApplet.IncarApplet').emit('clicked');pump()
            incar=frame.embedded_applet
            labels=[incar.sections[key].get_label() for key in ('d_start','d_elec','d_ionic','d_ismear')]
            assert 'ALGO' in labels[1] and 'NELM' in labels[1] and labels[1].startswith('Electronic steps'), labels
            # Standard sections are the first frame of the presets column (VASP basics first).
            column=incar.sections['d_elec'].get_parent().get_parent().get_parent()
            assert column.get_children()[0].get_label()=='Standard sections (VASP basics)'
            # Electronic steps and Smearing are ticked by default (user decision 2026-12-15).
            assert [incar.sections[k].get_active() for k in ('d_start','d_elec','d_ionic','d_ismear')]==[False,True,False,True]
            text=incar.preview.get_buffer().get_property('text')
            assert 'ALGO = F' in text and 'NELM = 100' in text and 'ISMEAR = 0' in text and 'PREC' not in text, text
            incar.sections['d_elec'].set_active(False);incar.reset();pump()
            assert incar.sections['d_elec'].get_active() and incar.sections['d_ismear'].get_active()
            frame.embedded_applet.potcar_button.clicked();pump()
            dialog=next(w for w in Gtk.Window.list_toplevels() if isinstance(w,PotcarDialog))
            assert dialog.species==['Cu','O','Cu']
            assert [c.get_active_text() for c in dialog.choices]==['Cu_pv','O','Cu_pv']
            assert dialog.get_widget_for_response(Gtk.ResponseType.APPLY).get_mapped()
            assert dialog.get_widget_for_response(Gtk.ResponseType.APPLY).get_sensitive()
            dialog.output.set_text(str(folder/'POTCAR'));dialog.response(Gtk.ResponseType.APPLY)
            expected=b''.join((library/n/'POTCAR').read_bytes() for n in ('Cu_pv','O','Cu_pv'))
            assert (folder/'POTCAR').read_bytes()==expected
            dialog.response(Gtk.ResponseType.APPLY);assert 'exists' in dialog.error.get_text()
            dialog.replace.set_active(True);dialog.response(Gtk.ResponseType.APPLY)
            assert 'Saved' in dialog.error.get_text()
            dialog.defaults_button.clicked();assert settings(store)['library']==str(library)
            for width,height in ((650,530),(460,400)):
                dialog.resize(width,height);pump()
                assert dialog.get_widget_for_response(Gtk.ResponseType.APPLY).get_mapped()
                scroll=dialog.get_content_area().get_children()[0]
                assert not scroll.get_hscrollbar().get_mapped()
            dialog.resize(650,530);pump();dialog.present();pump()
            shot=cairo.ImageSurface(cairo.FORMAT_ARGB32,dialog.get_allocated_width(),dialog.get_allocated_height())
            dialog.draw(cairo.Context(shot));shot.write_to_png('/tmp/p4vasp-potcar-generator.png')
            dialog.response(Gtk.ResponseType.CLOSE);pump()
            table=ElementTable(store,lambda:parent,lambda *args:errors.append(args))
            editor=table.open_element('Cu');pump()
            assert editor.potential.buttons['Cu_pv'].get_active()
            before=store.read('potcar')[1]
            editor.potential.buttons['Cu'].clicked()
            assert editor.potential.selected=='Cu'
            assert sum(b.get_active() for b in editor.potential.buttons.values())==1
            editor.potential.buttons['Cu'].clicked()
            assert editor.potential.buttons['Cu'].get_active()
            assert store.read('potcar')[1]==before  # Only Save persists the choice.
            assert 'ZVAL:' in editor.potential.metadata.get_text()
            editor.save_button.clicked();pump()
            assert preferred(settings(store),library,'Cu')=='Cu'
            editor=table.open_element('Cu');pump()
            assert editor.potential.selected=='Cu' and editor.potential.buttons['Cu'].get_active()
            for width in (520,420):
                editor.resize(width,720);pump()
                for button in editor.potential.buttons.values():
                    assert button.get_mapped()
                    x,_=button.translate_coordinates(editor.potential,0,0)
                    assert x>=0 and x+button.get_allocated_width()<=editor.potential.get_allocated_width()
            editor.present();pump()
            assert editor.save_button.get_mapped()
            shot=cairo.ImageSurface(cairo.FORMAT_ARGB32,editor.get_allocated_width(),editor.get_allocated_height())
            editor.draw(cairo.Context(shot));shot.write_to_png('/tmp/p4vasp-potcar-element.png')
            # A failed preference write rolls back other element edits.
            original_radius=table.data.rows[28][3]
            editor.fields[3].set_text('1.234')
            with patch.object(editor.potential,'save',side_effect=OSError('synthetic save failure')):
                editor.save_button.clicked()
            assert 'synthetic save failure' in editor.error.get_text()
            assert table.data.rows[28][3]==original_radius
            editor.response(Gtk.ResponseType.CANCEL);table.destroy()
            frame.xml.get_widget('astart p4vasp.applet.IncarApplet.IncarApplet').emit('clicked');pump()
            assert frame.embedded_applet.potcar_button.get_mapped()
            frame.embedded_applet.potcar_button.clicked();pump()
            dialog=next(w for w in Gtk.Window.list_toplevels() if isinstance(w,PotcarDialog) and w.get_visible())
            assert [c.get_active_text() for c in dialog.choices]==['Cu','O','Cu']
            dialog.response(Gtk.ResponseType.CLOSE)
            frame.xml.get_widget('astart p4vasp.applet.StructureWindowApplet.StructureWindowApplet').emit('clicked');pump()
            owner=frame.model_owner
            tool(owner._cairo_window.view_tools).emit('clicked');pump()
            confirm=next((w for w in Gtk.Window.list_toplevels() if isinstance(w,Gtk.MessageDialog) and w.get_visible()),None)
            if confirm is None:
                def texts(widget):
                    if isinstance(widget,Gtk.Label):return [widget.get_text()]
                    return [text for child in widget.get_children() for text in texts(child)] if isinstance(widget,Gtk.Container) else []
                raise AssertionError([(w.get_title(),texts(w)) for w in Gtk.Window.list_toplevels() if w.get_visible()])
            confirm.response(Gtk.ResponseType.CANCEL)
            assert (folder/'POTCAR').read_bytes()==expected
            tool(owner._cairo_window.view_tools).emit('clicked');pump()
            confirm=next(w for w in Gtk.Window.list_toplevels() if isinstance(w,Gtk.MessageDialog) and w.get_visible())
            confirm.response(Gtk.ResponseType.ACCEPT);pump()
            summary=next(w for w in Gtk.Window.list_toplevels() if isinstance(w,PotcarSummary))
            assert [r['name'] for r in summary.result['records']]==['Cu','O','Cu']
            assert (folder/'POTCAR').read_bytes()==b''.join((library/n/'POTCAR').read_bytes() for n in ('Cu','O','Cu'))
            summary.response(Gtk.ResponseType.CLOSE)
            assert source.read_text()==POSCAR and not errors,errors
            print('PASS POTCAR toolbar preview/Show, source folder not cwd, copyable summary, identical output, replace/cancel, no File entry, advanced INCAR and element defaults',flush=True)


if __name__=='__main__':
    try:main()
    except BaseException:traceback.print_exc();os._exit(1)
    os._exit(0)
