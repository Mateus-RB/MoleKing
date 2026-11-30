"""Element lookup: unknown elements are rejected, symbols are matched regardless of case."""
import os

import pytest

from MoleKing import Atom, Molecule, PeriodicTable, Psi4OUTfile

TESTS = os.path.dirname(os.path.abspath(__file__))


def test_unknown_symbol_raises():
    with pytest.raises(ValueError, match="Xx"):
        Atom("Xx", 0.0, 0.0, 0.0)


def test_unknown_atomic_number_raises():
    with pytest.raises(ValueError, match="200"):
        Atom(200, 0.0, 0.0, 0.0)


def test_unknown_symbol_in_addAtom_raises():
    with pytest.raises(ValueError):
        Molecule().addAtom("Qq", 0.0, 0.0, 0.0)


@pytest.mark.parametrize(("given", "symbol", "number"), [("BR", "Br", 35), ("cl", "Cl", 17), ("c", "C", 6), ("Fe", "Fe", 26)])
def test_symbol_case_is_normalised(given, symbol, number):
    atom = Atom(given, 0.0, 0.0, 0.0)
    assert atom.getAtomicSymbol() == symbol
    assert atom.getAtomicNumber() == number
    assert atom.getAtomicMass() > 0


def test_atom_from_number_has_symbol_and_mass():
    atom = Atom(8, 0.0, 0.0, 0.0)
    assert atom.getAtomicSymbol() == "O"
    assert atom.getAtomicMass() == pytest.approx(15.999, abs=0.01)


def test_psi4_bromine_atoms_have_mass():
    """Psi4 prints 'BR'; the four Br atoms must count in the molecular mass (~938 g/mol)."""
    mol = Psi4OUTfile(os.path.join(TESTS, "MK_Test.out")).getMolecule()
    assert mol.getMM() > 900


def test_python_periodic_table_still_works():
    table = PeriodicTable()
    assert table.getAtomicNumber("C") == 6
    assert table.getSymbol(6) == "C"
    assert table.getAtomicMass("C") == pytest.approx(12.011, abs=0.01)


def test_exact_lowercase_table_key_still_works():
    """Review finding 2: 'dice_ghost_label' is stored lowercase in the table; it must stay reachable."""
    atom = Atom("dice_ghost_label", 0.0, 0.0, 0.0)
    assert atom.getAtomicNumber() == 0
    assert atom.getAtomicSymbol() == "dice_ghost_label"


@pytest.mark.parametrize("given", ["CL", "cl", "Cl"])
def test_removeElement_ignores_case(given):
    """Review finding 3: symbols are stored normalised, so removeElement must normalise too."""
    mol = Molecule()
    mol.addAtom("CL", 0.0, 0.0, 0.0)
    mol.addAtom("H", 1.3, 0.0, 0.0)
    mol.removeElement(given)
    assert [a.getAtomicSymbol() for a in mol] == ["H"]


# --- B-32: trimming only harmless characters; never guess past a typo -----------------------

@pytest.mark.parametrize(("given", "symbol"), [("Cl\n", "Cl"), ("Cl\r\n", "Cl"), ("Br ", "Br"), (" Cl", "Cl"), ("O\t", "O")])
def test_line_endings_and_spaces_are_trimmed(given, symbol):
    assert Atom(given, 0.0, 0.0, 0.0).getAtomicSymbol() == symbol


@pytest.mark.parametrize("given", ["MnÓ", "C1", "Cl-", "C l"])
def test_invalid_characters_raise(given):
    with pytest.raises(ValueError, match="Invalid character"):
        Atom(given, 0.0, 0.0, 0.0)


@pytest.mark.parametrize(("given", "shown"), [("\ti", r"\ti"), ("\nb", r"\nb"), ("\fe", r"\fe"), ("\\cl", r"\cl")])
def test_python_escape_typos_raise_and_show_what_was_typed(given, shown):
    """'\\ti' (meant Ti) must not become iodine: leading control characters are never trimmed."""
    with pytest.raises(ValueError) as error:
        Atom(given, 0.0, 0.0, 0.0)
    assert shown in str(error.value)
