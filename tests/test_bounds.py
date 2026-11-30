"""Out-of-range indices and empty molecules give Python exceptions, never invalid memory reads or crashes.

Several of these cases crashed the interpreter before the fix, so each runs in a child process
(run_isolated) that prints the exception type it got.
"""
import subprocess
import sys
import textwrap

PRELUDE = """
import MoleKing as mk
def water():
    m = mk.Molecule()
    m.addAtom('O', 0.0, 0.0, 0.0); m.addAtom('H', 0.96, 0.0, 0.0); m.addAtom('H', -0.24, 0.93, 0.0)
    return m
"""


def run_isolated(code):
    """Run `code` in a fresh interpreter; return what it printed (stdout) or a crash marker."""
    script = PRELUDE + "try:\n" + textwrap.indent(textwrap.dedent(code), "    ") + \
        "\n    print('no error')\nexcept Exception as e:\n    print(type(e).__name__)\n"
    child = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True)
    if child.returncode != 0:
        return f"crash (exit {child.returncode})"
    return child.stdout.strip().splitlines()[-1]


def test_bondLength_out_of_range():
    assert run_isolated("water().bondLength(0, 7)") == "IndexError"


def test_valenceAngle_out_of_range():
    assert run_isolated("water().valenceAngle(0, 1, 9)") == "IndexError"


def test_torsion_out_of_range():
    assert run_isolated("water().torsion(0, 1, 2, 5)") == "IndexError"


def test_alignBond_out_of_range():
    assert run_isolated("water().alignBond(0, 9)") == "IndexError"


def test_removeAtom_out_of_range():
    assert run_isolated("water().removeAtom(10)") == "IndexError"


def test_RMSD_with_different_sizes():
    assert run_isolated("m = mk.Molecule(); m.addAtom('O', 0, 0, 0); water().RMSD(m)") == "ValueError"


def test_matrix_element_out_of_range():
    assert run_isolated("mk.Matrix([[1, 2], [3, 4]]).elem(5, 5)") == "IndexError"


def test_matrix_row_out_of_range():
    assert run_isolated("mk.Matrix([[1, 2], [3, 4]])[7]") == "IndexError"


def test_supramolecule_molecule_out_of_range():
    assert run_isolated("s = mk.SupraMolecule(); s.addMolecule(water()); s.getMolecule(5)") == "IndexError"


def test_str_of_empty_molecule():
    out = run_isolated("print(str(mk.Molecule()))")
    assert out == "no error"
    child = subprocess.run([sys.executable, "-c", PRELUDE + "print(str(mk.Molecule()))"], capture_output=True, text=True)
    assert child.stdout.strip() == "Molecule with no atoms, with charge 0 and multiplicity 1"


def test_zmatrix_of_empty_molecule(tmp_path):
    path = tmp_path / "empty.gjf"
    assert run_isolated(f"mk.Molecule().toGJF({str(path)!r}, zmatrix=True)") == "no error"
    lines = path.read_text().splitlines()
    charge_line = lines.index("0 1")
    assert lines[charge_line + 1].strip() == ""      # no atoms after the charge/multiplicity line


SUPRA = "s = mk.SupraMolecule(); s.addMolecule(water()); "


def test_supramolecule_addAtomToMolecule_out_of_range():
    assert run_isolated(SUPRA + "s.addAtomToMolecule(5, 'H', 0.0, 0.0, 0.0)") == "IndexError"


def test_supramolecule_removeAtom_out_of_range():
    assert run_isolated(SUPRA + "s.removeAtom(5, 0)") == "IndexError"


def test_supramolecule_removeElement_out_of_range():
    assert run_isolated(SUPRA + "s.removeElement(5, 'H')") == "IndexError"


def test_supramolecule_removeMolecule_out_of_range():
    assert run_isolated(SUPRA + "s.removeMolecule(5)") == "IndexError"
