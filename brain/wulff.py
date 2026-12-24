"""Nearest complete, atom-centred cubic ASE Wulff cluster."""
from io import StringIO
import json
import math
from pathlib import Path

DATA = json.loads((Path(__file__).resolve().parents[1]/"viewer/data/wulff.json").read_text(encoding="utf8"))


def nearest(target, candidates):
    return min(candidates, key=lambda x: (abs(x-target), x))


def build(element, *, atoms=None, diameter=None, vacuum=8.0):
    import ase
    from ase.cluster.cubic import FaceCenteredCubicFactory, BodyCenteredCubicFactory
    from ase.io import write
    import numpy as np

    symbol = element.strip().capitalize()
    if symbol not in DATA["metals"]:
        raise ValueError("Choose a metal from " + ", ".join(DATA["metals"]))
    if (atoms is None) == (diameter is None):
        raise ValueError("Specify either atoms or diameter in nm")
    if atoms is not None and (not isinstance(atoms, int) or not 2 <= atoms <= 10000):
        raise ValueError("Enter 2–10000 atoms")
    if diameter is not None and not 0.1 <= diameter <= 5:
        raise ValueError("Enter a diameter between 0.1 and 5 nm")
    if not 1 <= vacuum <= 50:
        raise ValueError("Enter 1–50 Å of vacuum on each side")
    record = DATA["metals"][symbol]
    kind, a = record["lattice"], record["lattice_A"]
    energies = record["surface_J_m2"]
    gamma = list(energies.values())
    base = FaceCenteredCubicFactory if kind == "fcc" else BodyCenteredCubicFactory

    class CubicCut(base):
        def get_layer_distance(self, miller, layers=1):
            # ASE's finite-spacing probe can fail for high-index BCC planes.
            # Project the conventional basis onto primitive Miller indices.
            # A half-integral basis projection inserts one extra layer.
            h, k, l = map(int, miller)
            half = (h+k+l) % 2 if kind == "bcc" else len({h%2, k%2, l%2}) > 1
            return layers * a / (math.hypot(h, k, l) * (2 if half else 1))

    factory = CubicCut()
    facets = [tuple(map(int, name)) for name in energies]
    # ASE's Wulff construction rounds scale * gamma / interlayer spacing.
    # Search the exact layer-change thresholds so diameter plateaus and
    # repeated atom counts never hide the next attainable shell.
    rates = np.array([g/factory.get_layer_distance(h) for g, h in zip(gamma, facets)])
    target = atoms if atoms is not None else diameter
    events = sorted({(i+0.5)/r for r in rates for i in range(192)})

    def sample(index):
        scale = (events[index]+events[index+1])/2
        layers = np.rint(scale*rates).astype(int)
        cluster = factory(symbol, facets, layers, latticeconstant=a)
        # Every site has an inversion partner in these centred FCC/BCC cuts.
        pos = cluster.positions
        center = (pos.max(axis=0)+pos.min(axis=0))/2
        span = float(2*np.linalg.norm(pos-center, axis=1).max()/10)
        value = len(cluster) if atoms is not None else span
        return value, cluster, span, layers.tolist()

    lo, hi = -1, 32
    while sample(hi)[0] < target:
        lo, hi = hi, hi + 64
        if hi+1 >= len(events):
            raise ValueError("Target exceeds the supported shell range")
    while hi-lo > 1:
        mid = (hi+lo)//2
        if sample(mid)[0] < target:
            lo = mid
        else:
            hi = mid
    candidates = {}
    for index in (max(0,lo), hi):
        value, cluster, span, layers = sample(index)
        if len(cluster) > 1:
            candidates[value] = (cluster, span, layers)
    best = nearest(target, candidates)
    cluster, span, layers = candidates[best]
    cluster.center(vacuum=vacuum)
    cluster.pbc = True
    stream = StringIO()
    write(stream, cluster, format="vasp", direct=True, sort=False, vasp5=True)
    return dict(element=symbol, lattice=kind, lattice_A=a, ase_version=ase.__version__,
                target=target, unit="atoms" if atoms is not None else "nm",
                candidates=sorted(candidates), atoms=len(cluster), diameter_nm=span,
                surface_J_m2=energies, layers=dict(zip(energies, layers)),
                source=DATA["source"], paper=DATA["paper"], lattice_source=DATA["lattice_source"],
                material_id=record["material_id"], reconstructed=record["reconstructed"], vacuum_A_per_side=vacuum,
                poscar=stream.getvalue())


if __name__ == "__main__":
    import sys
    try:
        print(json.dumps(dict(ok=True, result=build(**json.load(sys.stdin)))))
    except Exception as error:
        print(json.dumps(dict(ok=False, error=str(error))))
        sys.exit(1)
