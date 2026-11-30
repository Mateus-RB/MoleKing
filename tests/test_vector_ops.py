"""Vector3D arithmetic with Python 3 operators (bug 5)."""
import pytest

from MoleKing import Vector3D


def test_division():
    assert (Vector3D([2.0, 4.0, 6.0]) / 2).getVector() == [1.0, 2.0, 3.0]


def test_division_by_zero_raises():
    with pytest.raises(ZeroDivisionError):
        Vector3D([1.0, 2.0, 3.0]) / 0


def test_multiplication_both_sides():
    v = Vector3D([1.0, 2.0, 3.0])
    assert (v * 2).getVector() == [2.0, 4.0, 6.0]
    assert (2 * v).getVector() == [2.0, 4.0, 6.0]


def test_negation():
    assert (-Vector3D([1.0, -2.0, 3.0])).getVector() == [-1.0, 2.0, -3.0]
    assert (~Vector3D([1.0, -2.0, 3.0])).getVector() == [-1.0, 2.0, -3.0]   # old spelling kept
