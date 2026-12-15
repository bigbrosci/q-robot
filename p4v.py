#!/usr/bin/env python3
# Copyright (C) 2003 Orest Dubay <orest.dubay@univie.ac.at>




# Dispatch headless commands before importing any GTK/FLTK UI modules.
import sys
if __name__ == "__main__":
    cli_args = sys.argv[1:]
    if cli_args in (['--version'], ['-V']):
        from p4vasp.version import version_text
        print(version_text())
        raise SystemExit(0)
    if cli_args and cli_args[0] in ('potcar', 'pp'):
        from p4vasp.potcar_cli import main as potcar_main
        raise SystemExit(potcar_main(cli_args[1:]))
    from p4vasp.vasp_tools_launcher import is_tools_command
    if is_tools_command(cli_args):
        from p4vasp.vasp_tools_launcher import main as tools_main
        raise SystemExit(tools_main(cli_args))
    if cli_args and cli_args[0] == 'relax':
        from p4vasp.mlip_launcher import main as relax_main
        raise SystemExit(relax_main(cli_args[1:]))
    if cli_args and cli_args[0] == 'analyze':
        from p4vasp.analysis_cli import main as analyze_main
        raise SystemExit(analyze_main(cli_args[1:]))
    if cli_args and cli_args[0] == 'bulk':
        from p4vasp.bulk_cli import main as bulk_main
        raise SystemExit(bulk_main(cli_args[1:]))
    if cli_args and cli_args[0] == 'slab':
        from p4vasp.slab_cli import main as slab_main
        raise SystemExit(slab_main(cli_args[1:]))
    if cli_args and cli_args[0]=='--surface-replay':
        from p4vasp.surface_cli import main as surface_main
        raise SystemExit(surface_main(cli_args[1:]))
    if cli_args and cli_args[0]=='--dos-analysis':
        from p4vasp.dos_cli import main as dos_main
        raise SystemExit(dos_main(cli_args[1:]))
    if cli_args and cli_args[0] in ('--check-runtime', '--check-gui', '--check-models'):
        # Checks of a packaged build (install/windows/update_build.py).
        from p4vasp.release_check import COMMANDS
        COMMANDS[cli_args[0]](cli_args[1:])
    if any(a in ("-o", "--output", "-h", "--help") or
           a.startswith("--output=") or (a.startswith("-o") and len(a)>2)
           for a in cli_args):
        from p4vasp.render_cli import main as render_main
        raise SystemExit(render_main(cli_args))

    from p4vasp.dos_cli import is_dos_command
    if is_dos_command(cli_args):
        from p4vasp.dos_cli import main as dos_main
        raise SystemExit(dos_main(cli_args))

    # The interface is V2 (GTK4 + libadwaita). `--v2` is still accepted, as in 1.x
    # where it chose V2; `--check` opens the window and reports the GTK versions.
    if cli_args and cli_args[0] == '--v2':
        cli_args = cli_args[1:]
    from p4vasp.gtk4.app import main as v2_main
    raise SystemExit(v2_main(cli_args))
