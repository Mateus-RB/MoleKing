"""Tests for Molecule.alignFrame and the vector helpers rotateVector / inverseRotateVector."""
import itertools
import math

import pytest

from MoleKing import Molecule, rotateVector, inverseRotateVector

TOL = 1e-9


def ammonia_like():
    """Non-planar, non-symmetric 4-atom molecule (chirality-sensitive)."""
    mol = Molecule()
    mol.addAtom("N", 0.3, -0.2, 0.1)
    mol.addAtom("H", 1.2, 0.4, -0.3)
    mol.addAtom("H", -0.5, 0.6, 0.2)
    mol.addAtom("H", 0.1, -0.7, 1.0)
    return mol


def positions(mol):
    return [(a.getX(), a.getY(), a.getZ()) for a in mol]


def distance(p, q):
    return math.dist(p, q)


def triple_product(p0, p1, p2, p3):
    """Signed volume spanned by p1-p0, p2-p0, p3-p0 (changes sign under reflection)."""
    u = [p1[i] - p0[i] for i in range(3)]
    v = [p2[i] - p0[i] for i in range(3)]
    w = [p3[i] - p0[i] for i in range(3)]
    return (u[0] * (v[1] * w[2] - v[2] * w[1])
            - u[1] * (v[0] * w[2] - v[2] * w[0])
            + u[2] * (v[0] * w[1] - v[1] * w[0]))


AXIS_INDEX = {"x": 0, "y": 1, "z": 2}
FRAMES = [("z", "xz"), ("z", "yz"), ("x", "xy"), ("x", "xz"), ("y", "xy"), ("y", "yz")]


@pytest.mark.parametrize(("axis", "plane"), FRAMES)
def test_alignFrame_places_the_three_atoms(axis, plane):
    mol = ammonia_like()
    mol.alignFrame(0, 1, 2, axis=axis, plane=plane)
    a, b, c = positions(mol)[:3]

    first = AXIS_INDEX[axis]
    second = AXIS_INDEX[plane.replace(axis, "")]
    third = 3 - first - second

    assert a == pytest.approx((0.0, 0.0, 0.0), abs=TOL)
    assert b[first] > 0
    assert b[second] == pytest.approx(0.0, abs=TOL)
    assert b[third] == pytest.approx(0.0, abs=TOL)
    assert c[second] > 0
    assert c[third] == pytest.approx(0.0, abs=TOL)


@pytest.mark.parametrize(("axis", "plane"), FRAMES)
def test_alignFrame_is_a_proper_rotation(axis, plane):
    """Distances and handedness are kept (no reflection)."""
    mol = ammonia_like()
    before = positions(mol)
    mol.alignFrame(1, 2, 3, axis=axis, plane=plane)
    after = positions(mol)

    for i, j in itertools.combinations(range(len(before)), 2):
        assert distance(after[i], after[j]) == pytest.approx(distance(before[i], before[j]), abs=TOL)
    assert triple_product(*after) == pytest.approx(triple_product(*before), abs=TOL)


def test_alignFrame_returns_the_rotation_applied():
    mol = ammonia_like()
    before = positions(mol)
    R = mol.alignFrame(2, 0, 3)
    after = positions(mol)
    origin = before[2]

    # R is orthonormal
    for i in range(3):
        for j in range(3):
            dot = sum(R[i][k] * R[j][k] for k in range(3))
            assert dot == pytest.approx(1.0 if i == j else 0.0, abs=TOL)

    # new = R * (old - r_atom1)
    for old, new in zip(before, after):
        shifted = [old[k] - origin[k] for k in range(3)]
        assert rotateVector(R, shifted) == pytest.approx(list(new), abs=TOL)


def test_alignFrame_moves_charge_points():
    mol = ammonia_like()
    mol.addChargePoints(2.0, 1.0, -1.0, 0.5)
    before = positions(mol)
    R = mol.alignFrame(0, 1, 2)
    cp = [float(x) for x in mol.getChargePoints()[0][:3]]
    expected = rotateVector(R, [2.0 - before[0][0], 1.0 - before[0][1], -1.0 - before[0][2]])
    assert cp == pytest.approx(expected, abs=1e-5)   # getChargePoints prints 6 decimals


def test_alignFrame_updates_bonds_and_keeps_topology():
    mol = ammonia_like()
    bonds_before = mol.getIRCBonds()
    mol.alignFrame(0, 1, 2)
    assert mol.getIRCBonds() == bonds_before


@pytest.mark.parametrize(
    ("atoms", "message"),
    [
        ((0, 0, 1), "must be different"),
        ((0, 1, 4), "outside the molecule"),
        ((-1, 1, 2), "outside the molecule"),
    ],
)
def test_alignFrame_rejects_bad_atoms(atoms, message):
    with pytest.raises(ValueError, match=message):
        ammonia_like().alignFrame(*atoms)


def test_alignFrame_rejects_collinear_atoms():
    mol = Molecule()
    mol.addAtom("C", 0.0, 0.0, 0.0)
    mol.addAtom("O", 1.2, 0.0, 0.0)
    mol.addAtom("O", -1.2, 0.0, 0.0)
    with pytest.raises(ValueError, match="collinear"):
        mol.alignFrame(0, 1, 2)


@pytest.mark.parametrize(("axis", "plane"), [("z", "xy"), ("z", "zz"), ("x", "xyz"), ("w", "wx")])
def test_alignFrame_rejects_bad_plane(axis, plane):
    with pytest.raises(ValueError):
        ammonia_like().alignFrame(0, 1, 2, axis=axis, plane=plane)


# --- vector helpers (backlog item 2) ---

def test_rotate_then_inverse_gives_back_the_vector():
    R = ammonia_like().alignFrame(0, 1, 2)
    field = [1.0e-3, -2.0e-4, 5.0e-4]
    assert inverseRotateVector(R, rotateVector(R, field)) == pytest.approx(field, abs=1e-15)


def test_field_along_bond_ends_on_the_axis():
    """A field parallel to atom1->atom2 in the old frame points along +z after alignFrame(..., 'z')."""
    mol = ammonia_like()
    a, b = positions(mol)[:2]
    bond = [b[k] - a[k] for k in range(3)]
    norm = math.sqrt(sum(x * x for x in bond))
    field_old = [1.0e-3 * x / norm for x in bond]

    R = mol.alignFrame(0, 1, 2, axis="z", plane="xz")
    assert rotateVector(R, field_old) == pytest.approx([0.0, 0.0, 1.0e-3], abs=1e-15)
    assert inverseRotateVector(R, [0.0, 0.0, 1.0e-3]) == pytest.approx(field_old, abs=1e-15)


@pytest.mark.parametrize(
    ("R", "v"),
    [
        ([[1, 0, 0], [0, 1, 0]], [1, 0, 0]),
        ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [1, 0]),
    ],
)
def test_vector_helpers_reject_wrong_sizes(R, v):
    with pytest.raises(ValueError):
        rotateVector(R, v)
    with pytest.raises(ValueError):
        inverseRotateVector(R, v)
