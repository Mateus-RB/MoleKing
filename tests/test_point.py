"""Point: Cartesian storage with spherical coordinates computed on demand, and direct transforms."""
import math
import subprocess
import sys

import pytest

from MoleKing import Point, SphericalCoords, Vector3D


def test_spherical_coordinates_on_demand():
    r = math.sqrt(14.0)
    expected = [r, math.degrees(math.acos(3.0 / r)), math.degrees(math.atan2(2.0, 1.0))]
    assert Point(1.0, 2.0, 3.0).getCoords("s") == pytest.approx(expected, abs=1e-12)
    assert SphericalCoords(1.0, 2.0, 3.0, "c").toSpherical() == pytest.approx(expected, abs=1e-12)


@pytest.mark.parametrize("xyz", [(1.0, -1.0, 0.0), (-2.0, -0.5, 1.0), (0.3, -4.0, -2.0)])
def test_spherical_round_trip_for_negative_y(xyz):
    """phi must keep the sign of y (old acos formula folded y<0 onto y>0)."""
    sph = Point(*xyz).getCoords("s")
    assert 180.0 < sph[2] < 360.0
    assert SphericalCoords(*sph, "s").toCartesian() == pytest.approx(list(xyz), abs=1e-12)
    p = Point(*sph, "s")
    assert p.getCoords("c") == pytest.approx(list(xyz), abs=1e-12)


def test_spherical_input_is_kept():
    p = Point(2.0, 90.0, 270.0, "s")
    assert p.getCoords("c") == pytest.approx([0.0, -2.0, 0.0], abs=1e-12)
    assert p.getCoords("s") == pytest.approx([2.0, 90.0, 270.0], abs=1e-12)


def test_setCoord_radius_scales_distance():
    p = Point(1.0, 2.0, 2.0)               # r = 3
    p.setCoord("r", 6.0)
    assert p.getCoords("c") == pytest.approx([2.0, 4.0, 4.0], abs=1e-12)


def test_setCoord_cartesian_component():
    p = Point(1.0, 2.0, 3.0)
    p.setCoord("y", -5.0)
    assert p.getCoords("c") == [1.0, -5.0, 3.0]


def test_rotation_about_z():
    p = Point(1.0, 0.0, 0.0)
    p.rotation3D(90.0, Vector3D([0.0, 0.0, 1.0]))
    assert p.getCoords("c") == pytest.approx([0.0, 1.0, 0.0], abs=1e-12)


def test_rotation_about_tilted_axis_keeps_projection():
    axis = [1.0 / math.sqrt(3.0)] * 3
    p = Point(1.0, 0.0, 0.0)
    p.rotation3D(120.0, Vector3D(axis))      # 120 deg about (1,1,1) permutes the axes
    assert p.getCoords("c") == pytest.approx([0.0, 1.0, 0.0], abs=1e-12)


def test_translation_is_exact():
    p = Point(1.0, 2.0, 3.0)
    p.translation(Vector3D([0.5, -1.0, 2.0]))
    assert p.getCoords("c") == [1.5, 1.0, 5.0]


def test_default_point_is_origin():
    assert Point().getCoords("c") == [0.0, 0.0, 0.0]


def test_setCoord_unknown_name_raises_instead_of_exiting():
    """Run in a child process: the old code called exit() and killed the interpreter."""
    code = (
        "import MoleKing as mk\n"
        "try:\n"
        "    mk.Point(1, 2, 3).setCoord('q', 1.0)\n"
        "except ValueError:\n"
        "    print('ValueError')\n"
    )
    child = subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)
    assert child.stdout.strip() == "ValueError"
