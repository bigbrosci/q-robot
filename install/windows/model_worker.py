"""Frozen standalone Windows ASE/RDKit worker; communicates only over JSON pipes.

Also runs `p4v relax` with EMT (--relax, --relax-frames) and the cloud AI assistant's
requests (--anthropic), which need packages that have no wheels for MSYS2's Python."""
import json
import sys


def main():
    kind=sys.argv[1] if len(sys.argv)>1 else ''
    try:
        if kind=='--versions':
            import ase,rdkit,anthropic
            from importlib.metadata import version
            print(json.dumps({'ase':ase.__version__,'rdkit':rdkit.__version__,
                              'pymatgen':version('pymatgen'),'anthropic':anthropic.__version__,'python':sys.version}))
            return 0
        if kind=='--vasp-tools':
            # p4v energy / structure / minforce / ... from p4v.exe:
            # plain command-line arguments, text (or --json) on stdout.
            import vasp_tools
            return vasp_tools.main(sys.argv[2:])
        if kind=='--relax':
            # p4v relax / AI pre-relax with EMT (ASE); MACE and UMA need PyTorch, not bundled.
            import mlip_relax
            return mlip_relax.main(sys.argv[2:])
        if kind=='--relax-frames':
            from p4vasp.mlip_task import trajectory_frames
            print(json.dumps(dict(ok=True,**trajectory_frames(sys.argv[2]))),flush=True)
            return 0
        if kind=='--anthropic':
            # Cloud AI assistant: the SDK needs ordinary CPython wheels (p4vasp.ai.worker_client).
            from p4vasp.ai.worker_client import main as anthropic_main
            return anthropic_main()
        request=json.load(sys.stdin)
        if kind=='--dos-analysis':
            from p4vasp.dos_analysis import run_request
            result={'ok':True,'result':run_request(request)}
        elif kind=='--bulk':
            from p4vasp.ase_bulk import build_bulk
            result={'ok':True,'result':build_bulk(request)}
        elif kind=='--surface':
            from p4vasp.ase_surface import build_surface
            result={'ok':True,'result':build_surface(request)}
        elif kind=='--neb':
            from p4vasp.ase_neb import build_neb
            result={'ok':True,'result':build_neb(request)}
        elif kind=='--read-structure':
            from p4vasp.ase_import import read_structure
            result={'ok':True,'result':read_structure(request)}
        elif kind=='--vibrations':
            from p4vasp.vibrations import run_request
            result={'ok':True,'result':run_request(request)}
        elif kind=='--mp':
            from p4vasp.mp_import import run_request
            result={'ok':True,'result':run_request(request)}
        elif kind=='--smiles':
            from p4vasp.smiles_builder import build_geometry
            result=build_geometry(request.get('smiles'))
        else:raise ValueError('Use --bulk, --surface, --neb, --mp, --read-structure, --vibrations, --smiles or --anthropic with a JSON request on stdin, --vasp-tools or --relax with p4v arguments, or --relax-frames TRAJECTORY.')
        print(json.dumps(result,ensure_ascii=True),flush=True)
        return 0
    except Exception as error:
        print(json.dumps({'ok':False,'error':str(error)}),flush=True)
        return 2


if __name__=='__main__':sys.exit(main())
