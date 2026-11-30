"""RMSD: minimum over rotations and translations (unweighted Kabsch), atoms matched by index,
no reflections, neither molecule modified (B-24)."""
import math

import pytest

from MoleKing import Molecule, Vector3D


def chiral():
    """CHFClBr, a chiral tetrahedral centre."""
    mol = Molecule()
    for s, x, y, z in [("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63), ("F", -0.80, -0.80, 0.80),
                       ("Cl", -1.02, 1.02, -1.02), ("Br", 1.12, -1.12, -1.12)]:
        mol.addAtom(s, x, y, z)
    return mol


def positions(mol):
    return [a.getPos() for a in mol]


def test_rotated_and_translated_copy_gives_zero():
    a = chiral()
    b = chiral()
    b.spinMolecule(73.0, Vector3D([0.3, -0.5, 0.81]).normalize())
    b.spinMolecule(-41.0, "x")
    b.translation(Vector3D([4.0, -2.5, 7.0]))
    assert a.RMSD(b) < 1e-10


def test_neither_molecule_is_moved():
    a = chiral()
    a.translation(Vector3D([5.0, 0.0, 0.0]))
    b = chiral()
    b.spinMolecule(30.0, "z")
    before_a, before_b = positions(a), positions(b)
    a.RMSD(b)
    assert positions(a) == before_a
    assert positions(b) == before_b


def test_diatomic_reference_value():
    """Best fit of two bonds of lengths L1, L2: each atom off by |L1-L2|/2, so RMSD = |L1-L2|/2."""
    a = Molecule()
    a.addAtom("H", 0.0, 0.0, 0.0)
    a.addAtom("H", 0.74, 0.0, 0.0)
    b = Molecule()
    b.addAtom("H", 1.0, 1.0, 1.0)
    b.addAtom("H", 1.0, 1.0 + 0.84 / math.sqrt(2.0), 1.0 + 0.84 / math.sqrt(2.0))
    assert a.RMSD(b) == pytest.approx(0.05, abs=1e-12)


def test_mirror_image_is_not_superimposed():
    a = chiral()
    b = Molecule()
    for atom in chiral():
        x, y, z = atom.getPos()
        b.addAtom(atom.getAtomicSymbol(), x, y, -z)   # reflection through the xy plane
    assert a.RMSD(b) > 0.1


def test_different_sizes_raise():
    small = Molecule()
    small.addAtom("H", 0.0, 0.0, 0.0)
    with pytest.raises(ValueError, match="different numbers of atoms"):
        chiral().RMSD(small)


def test_no_atoms_raises():
    with pytest.raises(ValueError):
        Molecule().RMSD(Molecule())
