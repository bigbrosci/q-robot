"""Frozen standalone Windows ASE/RDKit worker; communicates only over JSON pipes."""
import json
import sys


def main():
    kind=sys.argv[1] if len(sys.argv)>1 else ''
    try:
        if kind=='--versions':
            import ase,rdkit
            from importlib.metadata import version
            print(json.dumps({'ase':ase.__version__,'rdkit':rdkit.__version__,
                              'pymatgen':version('pymatgen'),'python':sys.version}))
            return 0
        if kind=='--vasp-tools':
            # p4v energy / structure / minforce / ... from p4v.exe:
            # plain command-line arguments, text (or --json) on stdout.
            import vasp_tools
            return vasp_tools.main(sys.argv[2:])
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
        else:raise ValueError('Use --bulk, --surface, --neb, --mp, --read-structure, --vibrations or --smiles with a JSON request on stdin, or --vasp-tools with p4v tool arguments.')
        print(json.dumps(result,ensure_ascii=True),flush=True)
        return 0
    except Exception as error:
        print(json.dumps({'ok':False,'error':str(error)}),flush=True)
        return 2


if __name__=='__main__':sys.exit(main())
