"""Atoms obtained from a Molecule stay valid (shared atoms) and indexing follows Python lists."""
import gc

import pytest

from MoleKing import Atom, Molecule


def water():
    mol = Molecule()
    mol.addAtom("O", 0.0, 0.0, 0.0)
    mol.addAtom("H", 0.96, 0.0, 0.0)
    mol.addAtom("H", -0.24, 0.93, 0.0)
    return mol


def test_atom_edits_reach_molecule_after_it_grows():
    mol = water()
    atom = mol[0]
    for i in range(100):
        mol.addAtom("H", float(i), 5.0, 0.0)   # forces the atom storage to grow
    atom.setX(5.0)
    assert mol[0].getX() == 5.0


def test_in_place_edit_through_index():
    mol = water()
    mol[0].setAtomicCharge(0.5)
    mol[1].setNewPos(1.0, 1.0, 1.0)
    assert mol[0].getAtomicCharge() == 0.5
    assert mol[1].getPos() == [1.0, 1.0, 1.0]


def test_removed_atom_stays_valid_and_detached():
    mol = water()
    atom = mol[1]
    mol.removeAtom(1)
    assert len(mol) == 2
    assert atom.getX() == 0.96                 # still the same atom, now outside the molecule
    atom.setX(3.0)
    assert [a.getX() for a in mol] == [0.0, -0.24]


def test_atom_outlives_its_molecule():
    atom = water()[0]
    gc.collect()
    assert atom.getAtomicSymbol() == "O"
    assert atom.getPos() == [0.0, 0.0, 0.0]


def test_negative_indices_like_lists():
    mol = water()
    assert mol[-1].getX() == -0.24
    assert mol[-3].getAtomicSymbol() == "O"


@pytest.mark.parametrize("index", [3, 10, -4])
def test_index_out_of_range_raises(index):
    with pytest.raises(IndexError):
        water()[index]


def test_iteration_lists_all_atoms():
    assert [a.getAtomicSymbol() for a in water()] == ["O", "H", "H"]


def test_copy_has_its_own_atoms():
    mol = water()
    other = mol.copy()
    other[0].setX(7.0)
    assert mol[0].getX() == 0.0


def test_addAtom_stores_a_copy():
    """Unchanged behaviour: adding an Atom object adds a copy of it."""
    mol = water()
    atom = Atom("C", 1.0, 1.0, 1.0)
    mol.addAtom(atom)
    atom.setX(9.0)
    assert mol[-1].getX() == 1.0


# --- B-36: safe iteration protocol -------------------------------------------------------------

def test_molecule_is_iterable():
    import collections.abc
    assert isinstance(water(), collections.abc.Iterable)


def test_nested_loops():
    mol = water()
    pairs = [(a.getAtomicSymbol(), b.getAtomicSymbol()) for a in mol for b in mol]
    assert len(pairs) == 9


def test_adding_atoms_while_iterating_is_safe():
    mol = water()
    seen = 0
    for atom in mol:
        seen += 1
        if seen <= 3:
            mol.addAtom("H", 10.0 + seen, 0.0, 0.0)
    assert seen == 6 and len(mol) == 6     # like a Python list: the loop also visits atoms added during it


def test_huge_index_raises_index_error():
    with pytest.raises(IndexError):
        water()[2**40]


def test_iterator_returns_itself():
    it = iter(water())
    assert iter(it) is it
    assert next(it).getAtomicSymbol() == "O"
