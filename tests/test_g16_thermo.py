"""Thermochemistry getters raise instead of returning a silent 0.0 (bug 6)."""
import os

import pytest

from MoleKing import G16LOGfile

TESTS = os.path.dirname(os.path.abspath(__file__))
GETTERS = ["getZPE", "getZPVE", "getH", "getS", "getG", "get_sigmaR", "get_qEle", "get_qVib", "get_qRot", "get_qTrans", "get_qTot"]


@pytest.mark.parametrize("name", GETTERS)
def test_not_read_without_thermoAsw(name):
    f = G16LOGfile(os.path.join(TESTS, "MK_Thermo.log"))
    with pytest.raises(RuntimeError, match="thermoAsw=True"):
        getattr(f, name)()


@pytest.mark.parametrize("name", ["getZPE", "getZPVE", "getH", "getS", "getG"])
def test_no_frequency_job_in_link(name):
    f = G16LOGfile(os.path.join(TESTS, "MK_test1.log"), thermoAsw=True)
    with pytest.raises(RuntimeError, match="no thermochemistry"):
        getattr(f, name)()


def test_values_unchanged_with_thermoAsw():
    f = G16LOGfile(os.path.join(TESTS, "MK_Thermo.log"), thermoAsw=True)
    assert (f.getZPE(), f.getZPVE(), f.getH(), f.getS(), f.getG()) == (-76.451023, 13.20418, -76.447243, 45.112, -76.468677)
