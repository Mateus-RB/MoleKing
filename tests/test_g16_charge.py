"""Charge and multiplicity read as whole integers from the first ' Charge =' line of the link (bug 1).

Logs (g16, STO-3G): OH- (charge -1, singlet), H2O+ (charge +1, doublet), water dimer Counterpoise=2
(first line = supermolecule, then one line per fragment).
"""
import os

import pytest

from MoleKing import G16LOGfile

TESTS = os.path.dirname(os.path.abspath(__file__))


@pytest.mark.parametrize(("log", "charge", "mult"), [
    ("MK_charge_anion.log", -1, 1),
    ("MK_charge_cation.log", 1, 2),
    ("MK_counterpoise.log", 0, 1),
    ("MK_test1.log", 0, 1),
])
def test_charge_and_multiplicity(log, charge, mult):
    mol = G16LOGfile(os.path.join(TESTS, log)).getMolecule()
    assert (mol.getCharge(), mol.getMultiplicity()) == (charge, mult)


def test_two_digit_values(tmp_path):
    text = open(os.path.join(TESTS, "MK_test1.log")).read()
    text = text.replace(" Charge =  0 Multiplicity = 1", " Charge = 12 Multiplicity = 13", 1)
    path = tmp_path / "twodigits.log"
    path.write_text(text)
    mol = G16LOGfile(str(path)).getMolecule()
    assert (mol.getCharge(), mol.getMultiplicity()) == (12, 13)


def test_first_line_is_the_whole_system(tmp_path):
    """Counterpoise: later lines (fragments) must not overwrite the supermolecule's values."""
    text = open(os.path.join(TESTS, "MK_counterpoise.log")).read()
    text = text.replace(" Charge =  0 Multiplicity = 1 in fragment      2.", " Charge = -1 Multiplicity = 2 in fragment      2.", 1)
    path = tmp_path / "cp.log"
    path.write_text(text)
    mol = G16LOGfile(str(path)).getMolecule()
    assert (mol.getCharge(), mol.getMultiplicity()) == (0, 1)
