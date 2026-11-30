"""getEnergy() returns the highest-level total energy of the link (bug 2).

Logs: water, STO-3G, generated with g16 (2026-11-30). Reference values: Gaussian's archive entry for the
method (HF=, MP2=, ..., CCSD(T)=), printed with 7 decimals.
"""
import os

import pytest

from MoleKing import G16LOGfile

TESTS = os.path.dirname(os.path.abspath(__file__))

EXPECTED = {
    "MP2": -74.9983498,
    "MP3": -75.0079606,
    "MP4": -75.0108712,        # MP4(SDTQ)
    "CCSD": -75.0122427,
    "CCSDT": -75.0123101,      # CCSD(T)
    "QCISDT": -75.0123169,     # QCISD(T)
    "CISD": -75.0116567,
    "B2PLYPD3": -75.2109874,   # double hybrid: E(B2PLYPD3), archived as MP2=
    "mPW2PLYP": -75.214888,
}


@pytest.mark.parametrize("tag", sorted(EXPECTED))
def test_total_energy_of_correlated_methods(tag):
    energy = G16LOGfile(os.path.join(TESTS, f"MK_energy_{tag}.log")).getEnergy()
    assert energy == pytest.approx(EXPECTED[tag], abs=1e-7)


def test_scf_methods_unchanged():
    assert G16LOGfile(os.path.join(TESTS, "MK_test1.log")).getEnergy() == -155.045622249


def test_link_without_energy_raises(tmp_path):
    head = open(os.path.join(TESTS, "MK_test1.log")).read().splitlines()
    cut = [l for l in head if "SCF Done" not in l]
    path = tmp_path / "noenergy.log"
    path.write_text("\n".join(cut) + "\n")
    with pytest.raises(RuntimeError, match="no energy"):
        G16LOGfile(str(path)).getEnergy()
