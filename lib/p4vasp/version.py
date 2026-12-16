"""p4vasp-py3 release version: the single source of the version number.

Semantic Versioning (MAJOR.MINOR.PATCH); every published update bumps it and
adds a section to CHANGELOG.md at the repository root (rules there and in
AGENTS.md). 1.0.0 is the first numbered release (2026-12-11).
"""
VERSION = '1.16.10'
RELEASE_DATE = '2026-12-16'


def version_text():
    return 'p4vasp %s (%s)' % (VERSION, RELEASE_DATE or 'pre-release')
