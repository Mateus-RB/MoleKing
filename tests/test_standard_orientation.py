"""standardOrientation(): reference-free Cartesian coordinates (B-40b).

Centre of mass at the origin; principal axes of inertia with the longest extent (smallest moment) on z,
the middle on y, the shortest on x; signs from the third mass moment, then the first atom; molecules with
equal moments are fixed by their lowest-numbered atoms (as in a Z-matrix). Any orientation and position of
the same molecule must give the same coordinates.
"""
import math
import random

import pytest

from MoleKing import Molecule, Vector3D


def build(atoms):
    mol = Molecule()
    for s, x, y, z in atoms:
        mol.addAtom(s, x, y, z)
    return mol


def benzene():
    atoms = []
    for k in range(6):
        a = math.radians(60 * k)
        atoms.append(("C", 1.39 * math.cos(a), 1.39 * math.sin(a), 0.0))
        atoms.append(("H", 2.47 * math.cos(a), 2.47 * math.sin(a), 0.0))
    return atoms


def ammonia():
    atoms = [("N", 0.0, 0.0, 0.0)]
    for k in range(3):
        a = math.radians(120 * k)
        atoms.append(("H", 0.94 * math.cos(a), 0.94 * math.sin(a), -0.38))
    return atoms


MOLECULES = {
    "propanol-like (no symmetry)": [("C", 0.0, 0.0, 0.0), ("C", 1.52, 0.0, 0.0), ("C", 2.03, 1.43, 0.0),
                                    ("O", 3.45, 1.43, 0.12), ("H", -0.36, -1.02, 0.1), ("H", -0.36, 0.5, 0.9),
                                    ("H", 1.88, -0.52, -0.89), ("H", 1.66, 1.95, 0.89), ("H", 3.75, 2.33, 0.2)],
    "water (C2v)": [("O", 0.0, 0.0, 0.117), ("H", 0.0, 0.757, -0.469), ("H", 0.0, -0.757, -0.469)],
    "benzene (oblate top)": benzene(),
    "ammonia (oblate top)": ammonia(),
    "methane (spherical top)": [("C", 0.0, 0.0, 0.0), ("H", 0.63, 0.63, 0.63), ("H", -0.63, -0.63, 0.63),
                                ("H", -0.63, 0.63, -0.63), ("H", 0.63, -0.63, -0.63)],
    "CO2 (linear)": [("O", -1.16, 0.0, 0.0), ("C", 0.0, 0.0, 0.0), ("O", 1.16, 0.0, 0.0)],
    "CH3Cl (prolate top)": [("C", 0.0, 0.0, 0.0), ("Cl", 0.0, 0.0, 1.78), ("H", 1.03, 0.0, -0.36),
                            ("H", -0.515, 0.892, -0.36), ("H", -0.515, -0.892, -0.36)],
}


def scrambled(atoms, seed):
    """Same molecule, randomly rotated and translated."""
    rng = random.Random(seed)
    mol = build(atoms)
    for _ in range(3):
        axis = Vector3D([rng.uniform(-1, 1), rng.uniform(-1, 1), rng.uniform(-1, 1)]).normalize()
        mol.spinMolecule(rng.uniform(0, 360), axis)
    mol.translation(Vector3D([rng.uniform(-20, 20), rng.uniform(-20, 20), rng.uniform(-20, 20)]))
    return mol


def positions(mol):
    return [a.getPos() for a in mol]


@pytest.mark.parametrize("name", sorted(MOLECULES))
def test_any_orientation_gives_the_same_coordinates(name):
    reference = build(MOLECULES[name])
    reference.standardOrientation()
    for seed in range(50):
        mol = scrambled(MOLECULES[name], seed)
        mol.standardOrientation()
        for p, q in zip(positions(mol), positions(reference)):
            assert p == pytest.approx(q, abs=1e-8)


@pytest.mark.parametrize("name", sorted(MOLECULES))
def test_mass_centre_at_origin_and_axes_ordered(name):
    mol = scrambled(MOLECULES[name], 99)
    mol.standardOrientation()
    masses = [a.getAtomicMass() for a in mol]
    pos = positions(mol)
    total = sum(masses)
    centre = [sum(m * p[k] for m, p in zip(masses, pos)) / total for k in range(3)]
    assert centre == pytest.approx([0.0, 0.0, 0.0], abs=1e-10)
    # second moments sum m x_k^2: largest along z (longest extent), smallest along x
    spread = [sum(m * p[k] ** 2 for m, p in zip(masses, pos)) for k in range(3)]
    assert spread[0] <= spread[1] + 1e-9 <= spread[2] + 2e-9
    # off-diagonal second moments vanish (principal axes)
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        assert sum(m * p[i] * p[j] for m, p in zip(masses, pos)) == pytest.approx(0.0, abs=1e-8)


def test_planar_molecule_lies_in_the_yz_plane():
    mol = scrambled(MOLECULES["water (C2v)"], 3)
    mol.standardOrientation()
    assert [p[0] for p in positions(mol)] == pytest.approx([0.0, 0.0, 0.0], abs=1e-10)


def test_returns_the_rotation_applied():
    mol = scrambled(MOLECULES["propanol-like (no symmetry)"], 5)
    before = positions(mol)
    masses = [a.getAtomicMass() for a in mol]
    centre = [sum(m * p[k] for m, p in zip(masses, before)) / sum(masses) for k in range(3)]
    R = mol.standardOrientation()
    det = (R[0][0] * (R[1][1] * R[2][2] - R[1][2] * R[2][1]) - R[0][1] * (R[1][0] * R[2][2] - R[1][2] * R[2][0])
           + R[0][2] * (R[1][0] * R[2][1] - R[1][1] * R[2][0]))
    assert det == pytest.approx(1.0, abs=1e-12)     # proper rotation, never a reflection
    for old, new in zip(before, positions(mol)):
        shifted = [old[k] - centre[k] for k in range(3)]
        assert [sum(R[i][k] * shifted[k] for k in range(3)) for i in range(3)] == pytest.approx(new, abs=1e-10)


def test_charge_points_follow_the_atoms():
    mol = scrambled(MOLECULES["propanol-like (no symmetry)"], 8)
    mol.addChargePoints(4.0, -2.0, 1.0, 0.5)
    cp = [float(v) for v in mol.getChargePoints()[0][:3]]
    before = [math.dist(cp, p) for p in positions(mol)]
    mol.standardOrientation()
    cp = [float(v) for v in mol.getChargePoints()[0][:3]]
    assert [math.dist(cp, p) for p in positions(mol)] == pytest.approx(before, abs=1e-5)


def test_single_atom():
    mol = build([("Ne", 3.0, -1.0, 2.0)])
    mol.standardOrientation()
    assert positions(mol) == [pytest.approx([0.0, 0.0, 0.0], abs=1e-12)]
