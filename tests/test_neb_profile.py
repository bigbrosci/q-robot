import pytest

from brain.neb import read_profile


def images(root, energies):
    for index, energy in enumerate(energies):
        folder = root / str(index)
        folder.mkdir()
        (folder / 'OUTCAR').write_text(
            f'energy(sigma->0) = -21.0\nenergy(sigma->0) = {energy}\nfree energy TOTEN = -98.0 eV\n')


def test_numeric_order_and_discrete_barriers(tmp_path):
    images(tmp_path, [-4, -3.5, -2.5] + [-3.] * 7 + [-4.5])
    (tmp_path / 'INCAR').write_text('! IMAGES = 1\nSPRING = -5; IMAGES = 9 # test\n')
    profile = read_profile(tmp_path)
    assert profile.names[-2:] == ('9', '10')
    assert profile.relative[:3] == (0, 0.5, 1.5)
    assert (profile.forward, profile.reverse, profile.reaction) == (1.5, 2., -.5)


def test_reject_partial_or_ambiguous_path(tmp_path):
    images(tmp_path, [-4, -3, -5])
    (tmp_path / 'INCAR').write_text('IMAGES = 2\n')
    with pytest.raises(ValueError, match='IMAGES'):
        read_profile(tmp_path)
    (tmp_path / 'INCAR').unlink()
    (tmp_path / '1/OUTCAR').write_text('free energy TOTEN = -98.0 eV')
    with pytest.raises(ValueError, match='No DFT energy'):
        read_profile(tmp_path)
    (tmp_path / '1/OUTCAR').unlink()
    with pytest.raises(ValueError, match='1/OUTCAR'):
        read_profile(tmp_path)
    (tmp_path / '1').rename(tmp_path / '3')
    with pytest.raises(ValueError, match='duplicate'):
        read_profile(tmp_path)
