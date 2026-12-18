#!/usr/bin/env python3
"""Reading structures must not release the SWIG runtime capsule (1.1.1 fix).

FArray2D took over arrays that SWIG created without ownership (thisown = 1);
SWIG 4 then released one reference on its runtime type capsule per array that
it never took.  After a few files the capsule was freed while still in use and
Python crashed in the garbage collector or with a double free.  The check
reads vasprun.xml structures repeatedly and watches the capsule's count.
"""
import gc
from pathlib import Path
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT/'lib'))
sys.path.insert(0, str(ROOT/'test'))
from dos_fixtures import write_calculation  # noqa: E402

try:
    import cp4vasp  # noqa: F401
except ImportError as error:
    print('SWIG ownership: SKIP (cp4vasp not built: %s)' % error)
    raise SystemExit(0)
from p4vasp.SystemPM import XMLSystemPM  # noqa: E402

folder = write_calculation(Path(tempfile.mkdtemp(prefix='p4v-swig-')))
path = str(folder/'vasprun.xml')


def read_once():
    system = XMLSystemPM(path)
    structure = system.INITIAL_STRUCTURE
    assert len(structure) == 1
    del structure, system
    gc.collect()


read_once()  # creates the capsule and the caches
capsule = next((getattr(module, name) for key, module in list(sys.modules.items())
                if key.startswith('swig_runtime_data') for name in dir(module)
                if name.startswith('type_pointer_capsule')), None)
assert capsule is not None, 'SWIG runtime capsule not found'
before = sys.getrefcount(capsule)
for _ in range(20):
    read_once()
after = sys.getrefcount(capsule)
assert after >= before, 'capsule lost %d references in 20 reads' % (before-after)
print('PASS SWIG ownership: 20 structure reads keep the runtime capsule (%d -> %d references)' % (before, after))
