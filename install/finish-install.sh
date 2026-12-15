#!/usr/bin/env bash
# Shared by Unix installers; ROOT and APP_ARGS are provided by the backend.
# Science environment (ASE, RDKit, pymatgen) for Models, SMILES, DOS analysis and AI pre-relax.
# Installed automatically when missing or broken (user request 2026-12-15); a failure never stops
# the installation: p4vasp itself works without it.
setup_science() {
    SCIENCE_RESULT='SKIPPED (--deps-only or --build-only).'
    [[ "${SCIENCE:-1}" -eq 1 ]] || return 0
    if [[ "${P4VASP_SKIP_SCIENCE:-0}" == 1 ]]; then
        SCIENCE_RESULT='SKIPPED (--skip-science; later: bash install/install-science.sh).'
        return 0
    fi
    local science_python="$ROOT/.venv-science/bin/python"
    if [[ -x "$science_python" ]] && "$science_python" "$ROOT/install/check-science.py" >/dev/null 2>&1; then
        SCIENCE_RESULT='ALREADY INSTALLED.'
        return 0
    fi
    # Conda environment recorded by install/install-science-conda.sh.
    if [[ -f "$ROOT/.science-python" ]]; then
        science_python="$(head -n 1 "$ROOT/.science-python")"
        if [[ -x "$science_python" ]] && "$science_python" "$ROOT/install/check-science.py" >/dev/null 2>&1; then
            SCIENCE_RESULT="ALREADY INSTALLED (conda: $science_python)."
            return 0
        fi
    fi
    # Anaconda / Miniconda / Miniforge present: use a conda environment "p4vasp" (user request 2026-12-15).
    if [[ "${P4VASP_NO_CONDA:-0}" != 1 && -f "$ROOT/install/install-science-conda.sh" ]] \
            && bash "$ROOT/install/install-science-conda.sh" --find >/dev/null 2>&1; then
        echo "Conda found: installing the science environment (ASE, RDKit, pymatgen) into the conda environment '${P4VASP_CONDA_ENV:-p4vasp}'."
        echo 'This needs internet access and downloads a few hundred MB; it may take several minutes...'
        if bash "$ROOT/install/install-science-conda.sh"; then
            SCIENCE_RESULT="INSTALLED (conda environment ${P4VASP_CONDA_ENV:-p4vasp})."
            return 0
        fi
        echo 'The conda environment could not be set up; trying .venv-science instead.' >&2
    fi
    if [[ ! -f "$ROOT/install/install-science.sh" ]]; then
        SCIENCE_RESULT='SKIPPED (install/install-science.sh not found).'
        return 0
    fi
    echo 'Installing the science environment (ASE, RDKit, pymatgen) into .venv-science.'
    echo 'This needs internet access and downloads a few hundred MB; it may take several minutes...'
    if PYTHON="${PYTHON:-python3}" bash "$ROOT/install/install-science.sh"; then
        SCIENCE_RESULT='INSTALLED.'
    else
        SCIENCE_RESULT='FAILED (p4vasp still works; fix the error above, then run: bash install/install-science.sh, or bash install/install-science-conda.sh with Anaconda).'
    fi
}

finish_install() {
    local gui_result='SKIPPED (not requested; GUI not verified).'
    setup_science
    if [[ "$LAUNCH" -eq 1 ]]; then
        if [[ "$(uname -s)" != Darwin && -z "${DISPLAY:-}" && -z "${WAYLAND_DISPLAY:-}" ]]; then
            gui_result='SKIPPED (no graphical display; GUI not verified).'
        else
            echo 'Launching p4vasp; the GUI will close automatically after about 2 seconds...'
            if [[ "${APP_ARGS+x}" ]] && ((${#APP_ARGS[@]})); then
                P4VASP_INSTALL_PREVIEW=1 bash "$ROOT/bin/p4v.sh" "${APP_ARGS[@]}" || return $?
            else
                P4VASP_INSTALL_PREVIEW=1 bash "$ROOT/bin/p4v.sh" || return $?
            fi
            gui_result='PASSED (GUI displayed and closed successfully).'
        fi
    fi
    local launch_command alias_definition
    printf -v launch_command 'bash %q' "$ROOT/bin/p4v.sh"
    # Quote the alias value as literal shell text, including unusual path names.
    printf -v alias_definition 'alias p4v=%q' "$launch_command"
    local rc_file config_output shell_result='SKIPPED (--deps-only).' configured=0
    rc_file="$HOME/.bashrc"
    if [[ "${SHELL:-}" == */zsh || "${SHELL:-}" == zsh ]]; then
        rc_file="${ZDOTDIR:-$HOME}/.zshrc"
    fi
    # Optional explicit destination for automation; never change HOME for tests.
    if [[ -n "${P4VASP_SHELL_RC:-}" ]]; then
        rc_file="$P4VASP_SHELL_RC"
    fi
    if [[ "${CONFIGURE_SHELL:-1}" -eq 1 ]]; then
        local configure_script
        configure_script="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/configure-shell.py"
        if config_output="$("${PYTHON:-python3}" "$configure_script" "$rc_file" "$alias_definition" 2>&1)"; then
            shell_result='CONFIGURED.'
            configured=1
        else
            printf '%s\n' "$config_output" >&2
            shell_result='NOT CONFIGURED (see the error above).'
        fi
    fi
    echo
    echo '============================================================'
    echo '  p4vasp installation steps completed.'
    printf '  GUI startup check: %s\n' "$gui_result"
    printf '  Command setup: %s\n' "$shell_result"
    printf '  Science environment: %s\n' "$SCIENCE_RESULT"
    echo '============================================================'
    echo
    if [[ "$configured" -eq 1 ]]; then
        echo 'NEXT STEP: Run this command in your terminal:'
        if [[ "$rc_file" == "$HOME/.bashrc" ]]; then
            echo '  source ~/.bashrc'
        elif [[ "$rc_file" == "$HOME/.zshrc" ]]; then
            echo '  source ~/.zshrc'
        else
            printf '  source %q\n' "$rc_file"
        fi
    elif [[ "${CONFIGURE_SHELL:-1}" -eq 1 ]]; then
        echo 'NEXT STEP: Resolve the command-setup error above and rerun the installer.'
    else
        echo 'NEXT STEP: Run bash install/install.sh to build and configure p4vasp.'
    fi
    echo
    echo '------------------------------------------------------------'
    echo 'Common commands and image export: doc/usage_commands.md'
    echo '------------------------------------------------------------'
    echo '============================================================'
}
