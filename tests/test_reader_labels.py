"""ORCA/Psi4 outputs with non-element labels load as placeholder atoms (Z = 0, mass 0, original label).

Test logs (HF/STO-3G water, generated locally):
  MK_orca_pointcharge.out  ORCA input line 'Q 0.5 0 0 3.5'   -> printed as 'Q'
  MK_orca_dummy.out        ORCA input line 'DA 0 0 2.5'      -> printed as 'XX'
  MK_psi4_ghost.out        Psi4 ghost atoms '@He', 'Gh(H)'   -> printed as 'Gh(HE)', 'Gh(H)'
"""
import os

import pytest

from MoleKing import Atom, ORCALOGfile, Psi4OUTfile

TESTS = os.path.dirname(os.path.abspath(__file__))
WATER_MASS = 15.999 + 2 * 1.008


def symbols(mol):
    return [a.getAtomicSymbol() for a in mol]


def test_orca_point_charge_is_a_placeholder_atom():
    mol = ORCALOGfile(os.path.join(TESTS, "MK_orca_pointcharge.out")).getMolecule()
    assert symbols(mol) == ["O", "H", "H", "Q"]
    q = mol[3]
    assert q.getAtomicNumber() == 0
    assert q.getAtomicMass() == 0.0
    assert q.getPos() == [0.0, 0.0, 3.5]
    assert mol.getMM() == pytest.approx(WATER_MASS, abs=0.01)


def test_orca_dummy_atom_is_a_placeholder_atom():
    mol = ORCALOGfile(os.path.join(TESTS, "MK_orca_dummy.out")).getMolecule()
    assert symbols(mol) == ["O", "H", "H", "XX"]
    assert mol[3].getAtomicNumber() == 0
    assert mol.getMM() == pytest.approx(WATER_MASS, abs=0.01)


def test_psi4_ghost_atoms_are_placeholder_atoms():
    mol = Psi4OUTfile(os.path.join(TESTS, "MK_psi4_ghost.out")).getMolecule()
    assert symbols(mol) == ["O", "H", "H", "Gh(HE)", "Gh(H)"]
    assert [a.getAtomicNumber() for a in mol][3:] == [0, 0]
    assert mol.getMM() == pytest.approx(WATER_MASS, abs=0.01)


def test_user_code_still_rejects_unknown_symbols():
    """Placeholders are only created by the output readers."""
    with pytest.raises(ValueError):
        Atom("Q", 0.0, 0.0, 0.0)
