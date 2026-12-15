"""Actual full p4vasp frame: periodic tiles fit initially, on resize and maximize."""
import os
from pathlib import Path
import sys
import tempfile
import time
import traceback
from unittest.mock import patch

ROOT=Path(__file__).resolve().parents[1]

def main():
    from p4vasp import scheduler
    from p4vasp.gtk3 import Gtk,Gdk
    from p4vasp.applet import getAppletFrame
    from p4vasp.resource_data import ResourceStore
    import cairo
    assert Gtk.init_check()[0]
    Gtk.Settings.get_default().set_property('gtk-enable-animations',False)
    sys.excepthook=lambda *args:(traceback.print_exception(*args),os._exit(3))
    with tempfile.TemporaryDirectory() as name:
        folder=Path(name);os.chdir(folder);sys.argv=['p4v.py']
        ns={'__name__':'periodic_fit_regression'}
        exec(compile((ROOT/'p4v.py').read_text().split('\nschedule(init())')[0],str(ROOT/'p4v.py'),'exec'),ns)
        ns['schedule'](ns['init']())
        def pump(seconds=.4):
            end=time.monotonic()+seconds
            while time.monotonic()<end:
                next(scheduler())
                for _ in range(30):
                    if not Gtk.events_pending():break
                    Gtk.main_iteration_do(False)
                time.sleep(.005)
        pump(1)
        frame=getAppletFrame();assert frame is not None
        window=frame.root_window
        window.resize(640,480);pump()
        ns['startApplet'](None,'p4vasp.applet.ModelsApplet.ModelsApplet',frame);pump()
        models=frame.embedded_applet
        assert models.notebook.get_n_pages()==7 and not hasattr(models,'element_table')
        labels=[item.get_label() for item in frame.menubar.get_children()]
        assert labels.index('Settings')+1==labels.index('About') and 'Help' not in labels
        about_labels=[item.get_label() for item in frame.menubar.get_children()[labels.index('About')].get_submenu().get_children()]
        assert about_labels==['About p4vasp','License agreement','Acknowledgment','Check for updates…'],about_labels
        settings_labels=[item.get_label() for item in frame.getMenuItem(['Settings']).get_submenu().get_children()]
        assert settings_labels==['General','Elements'],settings_labels
        assert frame.xml.get_widget('save_settings') is None
        file_labels=[item.get_label() for item in frame.getMenuItem(['File']).get_submenu().get_children()]
        assert 'Save Settings' not in file_labels and any('Save' in (label or '') for label in file_labels)
        main_window=window
        settings_item=frame.getMenuItem(['Settings'])
        help_item=frame.menubar.get_children()[labels.index('About')]
        assert settings_item.translate_coordinates(window,0,0)[0]<help_item.translate_coordinates(window,0,0)[0]
        store=ResourceStore(ROOT,folder/'backups',user_root=folder/'profile')
        with patch('p4vasp.gtk3.element_table.ResourceStore',return_value=store):
            frame.getMenuItem(['Settings','General']).activate();pump()
        window=frame._settings_dialog;page=window.table
        # Settings › General opens the General tab; Settings › Elements the periodic table.
        assert [window.notebook.get_tab_label_text(window.notebook.get_nth_page(i)) for i in range(2)]==['General','Elements']
        assert window.notebook.get_current_page()==0 and window.general.sphere.get_value()==2.
        frame.getMenuItem(['Settings','Elements']).activate();pump()
        assert frame._settings_dialog is window and window.notebook.get_current_page()==1
        assert window.get_title()=='Settings'
        assert frame.embedded_applet is models
        assert frame.show_settings(page='elements') is window and window.notebook.get_current_page()==1
        window.resize(640,480);pump()
        def check():
            assert len(page.buttons)==118
            width,height=page.grid.get_allocated_width(),page.grid.get_allocated_height()
            gx,gy=page.grid.translate_coordinates(page,0,0)
            assert gx>=0 and gy>=0 and gx+width<=page.get_allocated_width() and gy+height<=page.get_allocated_height()
            for symbol,button in page.buttons.items():
                x,y=button.translate_coordinates(page.grid,0,0)
                assert button.get_mapped() and button.get_allocated_width()>1 and button.get_allocated_height()>1
                assert x>=0 and y>=0 and x+button.get_allocated_width()<=width and y+button.get_allocated_height()<=height,(symbol,x,y,width,height)
            print('FIT',window.get_allocated_width(),window.get_allocated_height(),width,height,page.grid.font_size,flush=True)
        check()
        sizes=[]
        for width,height in ((800,600),(1100,740),(600,400),(680,500)):
            window.resize(width,height);pump(.6);window.check_resize();pump(.2);check()
            sizes.append(page.grid.font_size)
            page.buttons['Og'].clicked();assert page.editor.symbol=='Og'
            page.editor.response(Gtk.ResponseType.CANCEL)
            pump(.1)
        assert sizes[1]>sizes[2]
        def capture(path):
            window.check_resize();pump()
            shot=cairo.ImageSurface(cairo.FORMAT_ARGB32,window.get_allocated_width(),window.get_allocated_height())
            window.draw(cairo.Context(shot));shot.write_to_png(path)
        capture('/tmp/p4vasp-periodic-fit-compact.png')
        window.maximize();pump(.8);check()
        if window.get_window().get_state() & Gdk.WindowState.MAXIMIZED:
            capture('/tmp/p4vasp-periodic-fit-maximized.png')
        else:   # plain Xvfb / Broadway have no window manager to maximize windows
            print('SKIP maximized check: no window manager',flush=True)
        window.unmaximize();window.resize(640,480);pump(.8);check()
        window.response(Gtk.ResponseType.CLOSE);pump()
        assert frame._settings_dialog is None and frame.embedded_applet is models
        window=main_window
        # Single atom uses the same fitter with its original 18-column/9-row layout.
        models.notebook.set_current_page(0);pump()
        page=models._page_contents[0]
        assert page.symbol is None and not page.generate.get_sensitive()
        for width,height in ((640,480),(1100,740),(600,400)):
            window.resize(width,height);pump(.6);check()
            page.buttons['Og'].clicked()
            assert page.symbol=='Og' and page.generate.get_sensitive()
            page.atom_dialog.response(Gtk.ResponseType.CANCEL)
        capture('/tmp/p4vasp-single-atom-fit-compact.png')
        window.maximize();pump(.8);check()
        capture('/tmp/p4vasp-single-atom-fit-maximized.png')
        window.unmaximize();window.resize(640,480);pump(.8);check()
        page.buttons['H'].clicked();assert page.symbol=='H'
        page.atom_dialog.response(Gtk.ResponseType.CANCEL)
        with patch('p4vasp.gtk3.element_table.ResourceStore',return_value=store):
            frame.getMenuItem(['Settings','Elements']).activate();pump()
        window=frame._settings_dialog;page=window.table;window.notebook.set_current_page(1);pump();check()
        assert models._page_contents[0].symbol=='H'
        assert not (folder/'profile').exists(),'Layout checks must not save user settings'
        page.buttons['Cu'].clicked();pump()
        page.editor.fields[7].set_text('1.25')
        page.editor.save_button.clicked();pump()
        assert page.data.rows[28][7]=='1.25'
        window.present();pump()
        capture('/tmp/p4vasp-settings-periodic.png')
        window.response(Gtk.ResponseType.CLOSE);pump()
        assert frame._settings_dialog is None
        with patch('p4vasp.gtk3.element_table.ResourceStore',return_value=store):
            frame.getMenuItem(['Settings','Elements']).activate();pump()
        assert frame._settings_dialog.table.data.rows[28][7]=='1.25'
        frame._settings_dialog.response(Gtk.ResponseType.CLOSE);pump()
        shot=cairo.ImageSurface(cairo.FORMAT_ARGB32,main_window.get_allocated_width(),main_window.get_allocated_height())
        main_window.draw(cairo.Context(shot));shot.write_to_png('/tmp/p4vasp-settings-menu.png')
        print('PASS Settings before Help, no Models data tab, reusable/close/reopen settings window, both periodic grids fit all sizes and model state preserved',flush=True)

if __name__=='__main__':
    main();os._exit(0)
