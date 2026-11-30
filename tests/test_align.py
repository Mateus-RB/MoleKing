"""alignMolecule(axis): largest axis of the molecule along `axis` (B-40a fixes)."""
import math

import pytest

from MoleKing import Molecule, Vector3D


def propanol_like():
    mol = Molecule()
    for s, x, y, z in [("C", 0.0, 0.0, 0.0), ("C", 1.52, 0.0, 0.0), ("C", 2.03, 1.43, 0.0),
                       ("O", 3.45, 1.43, 0.12), ("H", -0.36, -1.02, 0.1), ("H", -0.36, 0.5, 0.9),
                       ("H", 1.88, -0.52, -0.89), ("H", 1.66, 1.95, 0.89), ("H", 3.75, 2.33, 0.2)]:
        mol.addAtom(s, x, y, z)
    return mol


def positions(mol):
    return [a.getPos() for a in mol]


@pytest.mark.parametrize("axis", ["x", "y", "z"])
def test_result_does_not_depend_on_position(axis):
    """The principal axis is a property of the molecule, not of where it sits in space."""
    a = propanol_like()
    b = propanol_like()
    b.translation(Vector3D([25.0, -40.0, 13.0]))
    a.alignMolecule(axis)
    b.alignMolecule(axis)
    for p, q in zip(positions(a), positions(b)):
        assert p == pytest.approx(q, abs=1e-9)


def test_largest_extent_ends_on_axis():
    mol = propanol_like()
    mol.translation(Vector3D([8.0, 3.0, -5.0]))
    mol.alignMolecule("z")
    pos = positions(mol)
    spread = [sum(p[k] ** 2 for p in pos) for k in range(3)]
    assert spread[2] == max(spread)


def test_charge_points_rotate_with_atoms():
    mol = propanol_like()
    mol.addChargePoints(4.0, -2.0, 1.0, 0.5)
    mol.translation(Vector3D([3.0, 3.0, 3.0]))
    cp_before = [float(v) for v in mol.getChargePoints()[0][:3]]
    dist_before = [math.dist(cp_before, p) for p in positions(mol)]
    mol.alignMolecule("y")
    cp_after = [float(v) for v in mol.getChargePoints()[0][:3]]
    dist_after = [math.dist(cp_after, p) for p in positions(mol)]
    assert dist_after == pytest.approx(dist_before, abs=1e-5)   # getChargePoints prints 6 decimals
