"""B-29: index errors name the function, the index and the valid range (and whether counting starts at 0 or 1)."""
import pytest

from MoleKing import Matrix, Molecule


def water():
    mol = Molecule()
    for s, x in [("O", 0.0), ("H", 0.96), ("H", -0.3)]:
        mol.addAtom(s, x, 0.0, 0.0)
    return mol


CASES = [
    (lambda: water().getAtom(0), "getAtom: atom number 0 is outside 1 to 3 (getAtom counts atoms from 1)."),
    (lambda: water().getAtom(4), "getAtom: atom number 4 is outside 1 to 3 (getAtom counts atoms from 1)."),
    (lambda: water().bondLength(0, 9), "bondLength: atom index 9 is outside 0 to 2 (3 atoms)."),
    (lambda: water().valenceAngle(0, 1, 9), "valenceAngle: atom index 9 is outside 0 to 2 (3 atoms)."),
    (lambda: water().torsion(0, 1, 2, 9), "torsion: atom index 9 is outside 0 to 2 (3 atoms)."),
    (lambda: water().alignBond(0, 9), "alignBond: atom index 9 is outside 0 to 2 (3 atoms)."),
    (lambda: water().moveTail(9), "moveTail: atom index 9 is outside 0 to 2 (3 atoms)."),
    (lambda: Matrix([[1.0, 2.0], [3.0, 4.0]]).elem(5, 5), "Matrix.elem: element (5, 5) is outside 1..2 x 1..2 (elem counts from 1)."),
    (lambda: Matrix([[1.0, 2.0], [3.0, 4.0]]).elem(0, 1), "Matrix.elem: element (0, 1) is outside 1..2 x 1..2 (elem counts from 1)."),
    (lambda: Matrix([[1.0, 2.0], [3.0, 4.0]])[7], "Matrix: row 7 is outside 0 to 1 (2 rows)."),
    (lambda: Matrix([[1.0, 2.0], [3.0, 4.0]]).replace(5, 0, 1.0), "Matrix.replace: element (5, 0) is outside 0..1 x 0..1 (replace counts from 0)."),
]


@pytest.mark.parametrize(("call", "message"), CASES, ids=[m.split(":")[0] + str(i) for i, (_, m) in enumerate(CASES)])
def test_index_error_message(call, message):
    with pytest.raises(IndexError) as error:
        call()
    assert str(error.value) == message


def test_valid_indices_still_work():
    mol = water()
    assert mol.bondLength(0, 1) == pytest.approx(0.96)
    assert mol.getAtom(1)[0] == "8"
    m = Matrix([[1.0, 2.0], [3.0, 4.0]])
    assert m.elem(2, 2) == 4.0
    assert m[1] == [3.0, 4.0]
