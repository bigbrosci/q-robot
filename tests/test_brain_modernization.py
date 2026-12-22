from itertools import product
from pathlib import Path
import sys

import numpy as np
import pytest

from brain import data, data_analysis, eigenval, kpoints, lattice, vasprun, xdatcar


def test_skew_mic_and_mesh(tmp_path):
    cell = np.array([[2, 0, 0], [1.8, 1, 0], [0, 0, 6]])
    lines = "model\n1\n2 0 0\n1.8 1 0\n0 0 6\nH\n1\nDirect\n0 0 0\n".splitlines(True)
    poscar = tmp_path / "POSCAR"
    poscar.write_text("".join(lines))
    point = np.array([.49, .49, 0]) @ cell
    reference = min(np.linalg.norm(point - shift @ cell) for shift in product(range(-2, 3), repeat=3))
    assert lattice.get_distance(lines, point, np.zeros(3)) == pytest.approx(reference)
    assert kpoints._lattice_lengths(poscar) == pytest.approx(np.linalg.norm(cell, axis=1))
    assert kpoints.gamma_mesh([4, 5, 120]) == (10, 8, 1)
    with pytest.raises(ValueError):
        kpoints.gamma_mesh([1, 0, 1])


def test_cached_readers_follow_files(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    xml = Path("vasprun.xml")
    for value in (1, 2):
        Path("next.xml").write_text(f'<modeling><i name="efermi">{value}</i></modeling>')
        Path("next.xml").replace(xml)
        assert vasprun.get_fermi() == value
    trajectory = Path("XDATCAR")
    trajectory.write_text("model\n1\n2 0 0\n0 2 0\n0 0 2\nH\n1\n"
                          "Direct configuration= 1\n0 0 0\nDirect configuration= 2\n")
    assert xdatcar.get_block_num() == 1
    with pytest.raises(IndexError):
        xdatcar.get_block_from_xdatcar(2)
    with trajectory.open("a") as handle:
        handle.write("0.5 0 0\n")
    assert xdatcar.get_block_num() == 2
    assert xdatcar.get_atom_from_xdatcar(2, 1).startswith("0.5")


def test_dictionary_and_regression(tmp_path):
    data.save_dict_txt({"a": [1]}, tmp_path / "test")
    path = tmp_path / "test.txt"
    assert data.eval_dict_txt(path) == {"a": [1]}
    path.write_text("dict(a=1)")
    with pytest.raises(ValueError):
        data.eval_dict_txt(path)
    assert data_analysis.fit_linear_series([1, 2, 3], [3, 5, 7]).slope == pytest.approx(2)
    for x, y in [([1], [2]), ([1, 1], [1, 2]), ([1, 2], [1, np.nan])]:
        with pytest.raises(ValueError):
            data_analysis.fit_linear_series(x, y)


def test_interleaved_hse_and_spin(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    source = Path("EIGENVAL")
    header = " 1 1 1 2\nignored\nignored\nignored\ncalc\n2 3 1\n"
    blocks = "".join(f"\n 0.{n} 0.0 0.0 {w}\n 1 -{n}.0 {n}.0 1.0 0.0\n"
                     for n, w in enumerate([0., 1., 0.], 1))
    source.write_text(header + blocks)
    np.testing.assert_array_equal(eigenval.read_band_energies(spin="down"), [[1], [2], [3]])
    eigenval.save_eigenval_hse()
    np.testing.assert_array_equal(eigenval.read_band_energies("EIGENVAL-HSE"), [[-1], [-3]])
    Path("vasprun.xml").write_text('<modeling><i name="efermi">1</i></modeling>')
    Path("k_add").write_text("0 0 0\n0.5 0 0\n")
    eigenval.write_band_energy("EIGENVAL-HSE")
    np.testing.assert_allclose(np.loadtxt("band-ei.dat"), [[0, -2], [.5, -4]])
    before = Path("band-ei.dat").read_bytes()
    with pytest.raises(ValueError, match="k_add"):
        eigenval.write_band_energy()
    assert Path("band-ei.dat").read_bytes() == before
    with monkeypatch.context() as patch:
        patch.setitem(sys.modules, "pymatgen.io.vasp.outputs", None)
        np.testing.assert_array_equal(eigenval.read_band_energies(), [[-1], [-2], [-3]])
    source.write_text(header + blocks.rsplit("\n", 2)[0])
    with pytest.raises(ValueError, match="incomplete"):
        eigenval.read_band_energies()


def test_path_pairs_do_not_depend_on_blank_lines(tmp_path):
    path = tmp_path / "KPOINTS"
    text = "path\n3\nLine-mode\nReciprocal\n0 0 0 ! G\n0.5 0 0\n0.5 0 0\n0.5 0.5 0\n"
    path.write_text(text)
    lines, pairs = kpoints.read_kpoints_band(path)
    assert pairs == 2
    assert kpoints.get_one_pair_kpoint(lines, 1)[1] == [0., .25, .5]
    assert len(kpoints.get_k_add_lines(lines, pairs)) == 6
    path.write_text(text + "0 0 0\n")
    with pytest.raises(ValueError, match="pairs"):
        kpoints.read_kpoints_band(path)
