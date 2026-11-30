"""Atom comparison (bug 4): == / != with a 1e-10 A tolerance on the position; ordering by atomic number."""
import pytest

from MoleKing import Atom, Molecule, Vector3D


def test_identical_atoms():
    a, b = Atom("C", 1.0, 2.0, 3.0), Atom("C", 1.0, 2.0, 3.0)
    assert a == b
    assert not (a != b)


def test_rounding_noise_is_equal():
    a = Atom("C", 1.2345, -2.5, 3.75)
    b = Atom("C", 1.2345, -2.5, 3.75)
    axis = Vector3D([0.3, -0.4, 0.86]).normalize()
    b.rotationAxis(37.0, axis)
    b.rotationAxis(-37.0, axis)          # back where it was, up to ~1e-15 A
    assert a == b


def test_displacement_beyond_tolerance_is_different():
    a, b = Atom("C", 1.0, 2.0, 3.0), Atom("C", 1.0 + 1e-9, 2.0, 3.0)
    assert a != b
    assert not (a == b)


def test_different_element_is_different():
    assert Atom("C", 0.0, 0.0, 0.0) != Atom("N", 0.0, 0.0, 0.0)


def test_ordering_by_atomic_number():
    atoms = [Atom("O", 0.0, 0.0, 0.0), Atom("H", 0.0, 0.0, 0.0), Atom("Cl", 0.0, 0.0, 0.0), Atom("C", 0.0, 0.0, 0.0)]
    assert [a.getAtomicSymbol() for a in sorted(atoms)] == ["H", "C", "O", "Cl"]
    assert Atom("H", 0.0, 0.0, 0.0) < Atom("C", 0.0, 0.0, 0.0)
    assert Atom("Cl", 0.0, 0.0, 0.0) > Atom("O", 0.0, 0.0, 0.0)
    c1, c2 = Atom("C", 0.0, 0.0, 0.0), Atom("C", 5.0, 0.0, 0.0)
    assert c1 <= c2 and c1 >= c2 and not (c1 < c2)


def test_molecule_equality_after_rotation_round_trip():
    a = Molecule()
    for s, x, y, z in [("O", 0.1, 0.2, 0.3), ("H", 1.06, 0.2, 0.3), ("H", -0.14, 1.13, 0.3)]:
        a.addAtom(s, x, y, z)
    b = a.copy()
    b.spinMolecule(123.0, "z")
    b.spinMolecule(-123.0, "z")
    assert a == b
