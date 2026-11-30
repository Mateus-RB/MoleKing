"""Bonds, angles and dihedrals: same results as the original code, and fast for large molecules."""
import itertools
import math
import time

import pytest

from MoleKing import Molecule, PeriodicTable


def water_box(n_atoms):
    """Grid of water molecules 3.1 A apart (same generator as perf_audit/bench.py)."""
    n_mol = max(1, n_atoms // 3)
    side = math.ceil(n_mol ** (1 / 3))
    mol = Molecule()
    k = 0
    for i, j, l in itertools.product(range(side), repeat=3):
        if k == n_mol:
            break
        x, y, z = 3.1 * i, 3.1 * j, 3.1 * l
        mol.addAtom("O", x, y, z)
        mol.addAtom("H", x + 0.96, y, z)
        mol.addAtom("H", x - 0.24, y + 0.93, z)
        k += 1
    return mol


def alkane(n_atoms):
    """Zig-zag linear alkane with about n_atoms atoms (same generator as perf_audit/bench.py)."""
    n_c = max(2, (n_atoms - 2) // 3)
    mol = Molecule()
    for i in range(n_c):
        s = 1 if i % 2 == 0 else -1
        cx, cy = 1.25 * i, 0.45 * s
        mol.addAtom("C", cx, cy, 0.0)
        mol.addAtom("H", cx, cy + 0.63 * s, 0.89)
        mol.addAtom("H", cx, cy + 0.63 * s, -0.89)
    mol.addAtom("H", -1.09, 0.45, 0.0)
    last = n_c - 1
    mol.addAtom("H", 1.25 * last + 1.09, 0.45 * (1 if last % 2 == 0 else -1), 0.0)
    return mol


def oracle_bonds(mol, ratio=1.3):
    """Independent reference: pairs i<j with distance <= ratio * (r_i + r_j), in i-then-j order."""
    table = PeriodicTable()
    atoms = [(a.getAtomicSymbol(), a.getX(), a.getY(), a.getZ()) for a in mol]
    bonds = []
    for i, j in itertools.combinations(range(len(atoms)), 2):
        si, *pi = atoms[i]
        sj, *pj = atoms[j]
        if math.dist(pi, pj) <= ratio * (table.getCovalentRadii(si) + table.getCovalentRadii(sj)):
            bonds.append([i, j])
    return bonds


@pytest.mark.parametrize("make", [water_box, alkane])
def test_bonds_match_reference(make):
    mol = make(90)
    assert mol.getIRCBonds() == oracle_bonds(mol)


def test_small_molecule_topology_unchanged():
    """Values produced by the original build (main 0ece191)."""
    mol = Molecule()
    for s, x, y, z in [("C", 0, 0, 0), ("H", 0, 0, 1), ("H", 0, 1, 0), ("O", 1, 0, 0), ("H", 2, 0, 0)]:
        mol.addAtom(s, x, y, z)
    assert mol.getIRCBonds() == [[0, 1], [0, 2], [0, 3], [3, 4]]
    assert mol.getIRCAngles() == [[1, 0, 2], [1, 0, 3], [2, 0, 3], [0, 3, 4]]
    assert mol.getIRCDihedrals() == [[1, 0, 3, 4], [2, 0, 3, 4]]


def test_propane_topology_unchanged():
    """Values produced by the original build (main 0ece191) for the 11-atom alkane."""
    mol = alkane(11)
    assert mol.getIRCAngles() == [
        [1, 0, 2], [1, 0, 3], [1, 0, 9], [2, 0, 3], [2, 0, 9], [3, 0, 9], [0, 3, 4], [0, 3, 5], [0, 3, 6],
        [4, 3, 5], [4, 3, 6], [5, 3, 6], [3, 6, 7], [3, 6, 8], [3, 6, 10], [7, 6, 8], [7, 6, 10], [8, 6, 10]]
    assert mol.getIRCDihedrals() == [
        [1, 0, 3, 4], [1, 0, 3, 5], [1, 0, 3, 6], [2, 0, 3, 4], [2, 0, 3, 5], [2, 0, 3, 6],
        [9, 0, 3, 4], [9, 0, 3, 5], [9, 0, 3, 6], [0, 3, 6, 7], [0, 3, 6, 8], [0, 3, 6, 10],
        [4, 3, 6, 7], [4, 3, 6, 8], [4, 3, 6, 10], [5, 3, 6, 7], [5, 3, 6, 8], [5, 3, 6, 10]]


def test_bonds_of_3000_atoms_are_fast():
    mol = water_box(3000)
    start = time.perf_counter()
    mol.getIRCBonds()
    assert time.perf_counter() - start < 0.2


def test_zmatrix_of_3000_atoms_is_fast(tmp_path):
    """The Z-matrix writer does not need bonds/angles/dihedrals."""
    mol = alkane(3000)
    start = time.perf_counter()
    mol.toGJF(str(tmp_path / "big.gjf"), zmatrix=True)
    assert time.perf_counter() - start < 0.1


def test_bonds_follow_added_atom():
    """Review finding 6: the topology cache must not go stale when atoms are added."""
    mol = Molecule()
    mol.addAtom("O", 0.0, 0.0, 0.0)
    mol.addAtom("H", 0.96, 0.0, 0.0)
    assert mol.getIRCBonds() == [[0, 1]]
    mol.addAtom("H", -0.24, 0.93, 0.0)
    assert mol.getIRCBonds() == [[0, 1], [0, 2]]


def test_bonds_follow_removed_atom():
    mol = Molecule()
    mol.addAtom("O", 0.0, 0.0, 0.0)
    mol.addAtom("H", 0.96, 0.0, 0.0)
    mol.addAtom("H", -0.24, 0.93, 0.0)
    assert mol.getIRCBonds() == [[0, 1], [0, 2]]
    mol.removeAtom(1)
    assert mol.getIRCBonds() == [[0, 1]]
    mol.removeElement("H")
    assert mol.getIRCBonds() == []
