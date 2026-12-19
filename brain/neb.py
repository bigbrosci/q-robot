"""Discrete VASP NEB profiles. No interpolation or convergence inference."""
from dataclasses import dataclass
from math import isfinite
from pathlib import Path
import re

from .outcar import get_energy


@dataclass(frozen=True)
class Profile:
    names: tuple
    energies: tuple

    @property
    def relative(self):
        return tuple(e - self.energies[0] for e in self.energies)

    @property
    def forward(self):
        return max(self.energies) - self.energies[0]

    @property
    def reverse(self):
        return max(self.energies) - self.energies[-1]

    @property
    def reaction(self):
        return self.energies[-1] - self.energies[0]


def read_profile(folder):
    """Require both endpoints and every numbered OUTCAR, including IMAGES + 1."""
    root = Path(folder)
    images = sorted((p for p in root.iterdir() if p.name.isascii() and p.name.isdigit() and p.is_dir()),
                    key=lambda p: int(p.name))
    if len(images) < 3:
        raise ValueError('Select the NEB root with 00, 01, … including both endpoints.')
    for index, image in enumerate(images):
        if int(image.name) != index:
            raise ValueError(f'Missing or duplicate NEB image near {index:02d} ({image.name}).')
    incar = root/'INCAR'
    if incar.is_file():
        with incar.open(errors='replace') as stream:
            for line in stream:
                match = re.search(r'(?:^|;)\s*IMAGES\s*=\s*(\d+)\b', re.split('[!#]', line)[0], re.I)
                if match and int(match[1]) != len(images) - 2:
                    raise ValueError(f'INCAR IMAGES = {match[1]} requires {int(match[1])+2} folders with endpoints.')
    energies = []
    for image in images:
        path = image/'OUTCAR'
        if not path.is_file():
            raise ValueError(f'Missing {image.name}/OUTCAR')
        energy = get_energy(path)
        if not isfinite(energy):
            raise ValueError(f'Invalid energy in {path}')
        energies.append(energy)
    return Profile(tuple(p.name for p in images), tuple(energies))
