"""Regression record for the targeted G16 reader (B-39) on jobs that exercise every reader path.

Logs (g16, STO-3G, 2026-11-30): optimisation, TD, optimisation + TD (one excitation block per step), NoSymm
optimisation (input orientation only), point charges (Charge), UHF opt+freq of H2O+ (open shell, one-line
beta blocks), Freq=HPModes.
"""
import os

import pytest

from MoleKing import G16LOGfile

TESTS = os.path.dirname(os.path.abspath(__file__))


def log(name, **flags):
    return G16LOGfile(os.path.join(TESTS, f"MK_reader_{name}.log"), **flags)


@pytest.mark.parametrize(("name", "energy", "dipole", "homo", "lumo"), [
    ("opt", -74.965901217, 1.7092, -0.39262, 0.58179),
    ("nosymm", -74.965901217, 1.7092, -0.39262, 0.58179),
    ("td", -112.353744207, 1.5452, -0.35258, 0.28215),
    ("opttd", -112.339910962, 1.6161, -0.36044, 0.25317),
    ("pcsp", -74.98502232, 1.7258, -0.39052, 0.60558),
    ("hp", -74.962946681, 1.7257, -0.39124, 0.60558),
])
def test_last_values(name, energy, dipole, homo, lumo):
    f = log(name)
    assert f.getEnergy() == pytest.approx(energy, abs=1e-9)
    assert (f.getDipole(), f.getHOMO(), f.getLUMO()) == (dipole, homo, lumo)


def test_open_shell_one_line_beta_blocks():
    """H2O+ has 4 beta occupied orbitals (one line): the old reader lost the beta HOMO there."""
    f = log("uhffreq", thermoAsw=True)
    assert f.getHOMO() == [-1.02737, -0.96783]
    assert f.getLUMO() == [0.02345, -0.19568]
    assert f.getVibFrequencies() == [1630.5365, 3790.2874, 3919.2262]


def test_all_states_of_a_td_job():
    t = log("td", tdAsw=True).getTransitions()
    assert sorted(t) == [1, 2, 3]
    assert t[3] == {"Energy": 11.2707, "Oscillation_Strength": 0.2136, "Wavelength": 110.01}


def test_td_optimisation_keeps_the_last_block():
    t = log("opttd", tdAsw=True).getTransitions()
    assert t == {1: {"Energy": 3.3193, "Oscillation_Strength": 0.0, "Wavelength": 373.53},
                 2: {"Energy": 7.5554, "Oscillation_Strength": 0.0079, "Wavelength": 164.1}}


def test_point_charges():
    m = log("pcsp", cpAsw=True).getMolecule()
    assert len(m) == 3 and len(m.getChargePoints()) == 2
