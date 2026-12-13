"""Frozen GUI-to-model-worker diagnostics using only temporary synthetic inputs."""
import json
import os
from pathlib import Path
import sys
import time
import traceback


def main(args):
    if len(args)!=1:raise SystemExit('Usage: --check-models NEW_OUTPUT_DIR')
    out=Path(args[0]).resolve()
    if out.exists() and any(out.iterdir()):raise SystemExit('Model check requires a new or empty output directory')
    out.mkdir(parents=True,exist_ok=True)
    report={'frozen':bool(getattr(sys,'frozen',False)),'checks':[]}
    status=1
    try:
        from io import StringIO
        from unittest.mock import patch
        from p4vasp.gtk3 import Gtk,Gdk,GLib
        from p4vasp.model_worker import bundled_worker,launch_options
        from p4vasp.applet.ModelsApplet import ModelsApplet
        from p4vasp.Structure import Structure
        import p4vasp.gtk3.bulk as bulk_module
        import p4vasp.gtk3.gas_phase as gas_module
        import p4vasp.gtk3.surface as surface_module
        import cp4vasp
        import subprocess
        assert Gtk.init_check()[0]
        worker=bundled_worker();assert worker is not None,'Bundled model worker missing'
        versions=subprocess.run([str(worker),'--versions'],capture_output=True,text=True,timeout=30,check=True,
                                **launch_options([str(worker),'--versions']))
        report['versions']=json.loads(versions.stdout)
        report['checks'].append('bundled ASE/RDKit version query with isolated child environment')
        # p4v.exe energy/supercell/...: the launcher hands them to the worker.
        tools_dir=out/'vasp-tools';tools_dir.mkdir()
        (tools_dir/'POSCAR').write_text('probe\n1.0\n3 0 0\n0 3 0\n0 0 3\nH\n2\nDirect\n0 0 0\n0.5 0.5 0.5\n',encoding='utf-8')
        command=[str(worker),'--vasp-tools','supercell','POSCAR','2','1','1','--json']
        tools=subprocess.run(command,capture_output=True,text=True,timeout=60,cwd=tools_dir,**launch_options(command))
        tools_result=json.loads(tools.stdout)
        assert tools.returncode==0 and tools_result['ok'] and tools_result['result']['natoms']==4,tools.stdout+tools.stderr
        assert (tools_dir/'POSCAR_2x1x1').is_file()
        report['checks'].append('bundled worker runs p4v tools (supercell --json) for p4v.exe')
        from p4vasp.SystemPM import getSystem
        xyz=out/'import.xyz'
        xyz.write_text('2\nimport probe\nH -1 0 0\nH 1 0 0\n',encoding='utf-8')
        imported=getSystem(xyz)
        assert len(imported.INITIAL_STRUCTURE)==2 and imported.ASE_IMPORT_INFO['boxed']
        assert imported.ASE_IMPORT_INFO['cell']==[[22,0,0],[0,20,0],[0,0,20]]
        report['checks'].append('frozen getSystem -> bundled ASE XYZ reader -> 10 Angstrom padding on each side')
        cp4vasp.VisInit()
        window=Gtk.Window();window.set_default_size(1000,700)
        models=ModelsApplet();window.add(models.createPanel());models.initUI();window.show_all()
        assert not hasattr(models,'gas_phase_page') and not hasattr(models,'bulk_page') and not hasattr(models,'element_table')
        report['checks'].append('Models hidden pages deferred until first tab selection')
        def pump(until=lambda:True,timeout=30):
            end=time.monotonic()+timeout
            while time.monotonic()<end:
                cp4vasp.VisCheck()
                for _ in range(15):
                    if not Gtk.events_pending():break
                    Gtk.main_iteration()
                if until():return
                time.sleep(.01)
            raise RuntimeError('Timed out waiting for the model GUI worker')
        def screenshot(name):
            for _ in range(10):pump();time.sleep(.02)
            Gdk.pixbuf_get_from_window(window.get_window(),0,0,window.get_allocated_width(),window.get_allocated_height()).savev(str(out/name),'png',[],[])
        def auto_dialog(original,name):
            def create(*args,**kwargs):
                kwargs['folder_name']=name
                dialog=original(*args,**kwargs);dialog.folder.set_text(str(out))
                GLib.timeout_add(100,lambda:(dialog.dialog.response(Gtk.ResponseType.OK),False)[1])
                return dialog
            return create
        models.notebook.set_current_page(2);bulk=models.bulk_page
        assert 'included' in bulk.install_hint.caption.get_text() and not bulk.install_hint.copy_button.get_sensitive()
        bulk.mode.set_active(2)
        for field in bulk.repeat:field.set_text('2')
        ticks=[];timer=GLib.timeout_add(20,lambda:(ticks.append(1),True)[1])
        bulk.build_button.clicked();pump(lambda:bulk.task is None,60);GLib.source_remove(timer)
        assert bulk.result is not None,bulk.status.get_text()
        assert bulk.result['atoms']==32 and ticks,'Bulk worker failed or GUI blocked'
        bulk.preview_button.clicked();pump()
        assert bulk.preview_window is not None and len(bulk.preview_window.structure)==32
        with patch.object(bulk_module,'InputFolderDialog',side_effect=auto_dialog(bulk_module.InputFolderDialog,'Cu_bulk')):
            bulk.save_button.clicked()
        structure=Structure();structure.read(str(out/'Cu_bulk/POSCAR'));assert len(structure)==32
        assert (out/'Cu_bulk/POSCAR').read_text()==bulk.result['poscar']
        screenshot('bulk.png');bulk.close_preview()
        report['checks'].append('actual bulk GUI -> bundled ASE -> 32 Cu atoms -> native preview -> real POSCAR save dialog')
        models.notebook.set_current_page(3);surface=models.surface_page
        surface.build_button.clicked();pump(lambda:surface.task is None,60)
        assert surface.result is not None,surface.status.get_text()
        assert surface.result['atoms']==16 and surface.result['fixed_atoms']==8
        surface.bottom_button.set_active(True);pump()
        assert abs(surface.result['vacuum_bottom']-.1)<1e-10
        surface.preview_button.clicked();pump()
        assert surface.preview_window.get_visible() and len(surface.preview_window.get_child().constrained)==8
        with patch.object(surface_module,'InputFolderDialog',side_effect=auto_dialog(surface_module.InputFolderDialog,'Cu_surface')):
            surface.save_button.clicked()
        saved=Structure(str(out/'Cu_surface/POSCAR'))
        assert len(saved)==16 and sum(not all(flag) for flag in saved.selective)==8
        saved.setCartesian();assert abs(min(p[2] for p in saved)-.1)<1e-10
        assert (out/'Cu_surface/surface.json').is_file()
        assert (out/'Cu_surface/rebuild_surface.py').is_file()
        assert (out/'Cu_surface/rebuild_surface.sh').is_file()
        screenshot('surface.png');surface.close_preview()
        report['checks'].append('actual surface GUI -> bundled ASE Cu(111) -> fixed bottom layers/preview -> POSCAR and metadata save')
        from p4vasp.windows_dos_check import check_dos
        check_dos(out,pump,report)
        models.notebook.set_current_page(1);gas=models.gas_phase_page
        assert 'included' in gas.install_hint.caption.get_text()
        gas.smiles_entry.set_text('CCO');gas.build_button.clicked();pump(lambda:gas.task is None,90)
        assert gas.generated is not None,gas.status.get_text()
        assert len(gas.generated.symbols)==9 and gas.charge.get_text()=='0'
        assert gas.multiplicity.get_text()=='1','Build 3D must default to singlet multiplicity'
        gas.charge.set_text('');gas.multiplicity.set_text('')
        gas.preview_button.clicked();pump()
        assert gas.preview_window is not None and len(gas.preview_window.structure)==9
        with patch.object(gas_module,'InputFolderDialog',side_effect=auto_dialog(gas_module.InputFolderDialog,'ethanol_gas')):
            gas.generate_button.clicked()
        structure=Structure();structure.read(str(out/'ethanol_gas/POSCAR'));assert len(structure)==9
        assert {p.name for p in (out/'ethanol_gas').iterdir()}=={'INCAR','KPOINTS','POSCAR'}
        assert 'charge=0; multiplicity=1' in (out/'ethanol_gas/INCAR').read_text()
        assert gas.charge.get_text()=='0' and gas.multiplicity.get_text()=='1'
        screenshot('smiles.png');gas.close_preview()
        report['checks'].append('actual SMILES GUI -> bundled RDKit ethanol optimization -> native preview -> three-file export')
        bad=subprocess.run([str(worker),'--smiles'],input=json.dumps({'smiles':'[Na+].[Cl-]'}),capture_output=True,
                           text=True,timeout=30,**launch_options([str(worker),'--smiles']))
        assert bad.returncode and 'fragments' in json.loads(bad.stdout)['error'].lower()
        report['checks'].append('unsupported multi-fragment SMILES rejected without fake geometry')
        from p4vasp.smiles_builder import SmilesTask
        finished=[]
        task=SmilesTask('C'*60,lambda result,error:finished.append((result,error)))
        task.start()
        pump(lambda:task.process is not None,10)
        task.cancel();pump(lambda:bool(finished),15)
        assert finished[0][0] is None and task.process.poll() is not None
        report['checks'].append('frozen caller cancellation terminates and reaps bundled worker')
        report['ok']=True;status=0
    except BaseException:
        report['ok']=False;report['error']=traceback.format_exc()
    (out/'report.json').write_text(json.dumps(report,ensure_ascii=False,indent=2),encoding='utf-8')
    print(json.dumps(report,ensure_ascii=True),flush=True)
    os._exit(status)
