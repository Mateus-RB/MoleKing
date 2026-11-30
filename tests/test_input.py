"""Tests for Molecule.toGJF: argument checks, electric field writing, and no side effects."""
import pytest

from MoleKing import Molecule


def water():
    mol = Molecule()
    mol.addAtom("O", 0.0, 0.0, 0.0)
    mol.addAtom("H", 0.96, 0.0, 0.0)
    mol.addAtom("H", -0.24, 0.93, 0.0)
    return mol


def route_line(gjf_text):
    return next(line for line in gjf_text.splitlines() if line.startswith("#"))


# --- bondFixer (backlog item 3) ---

@pytest.mark.parametrize("bond_fixer", [[0], [0, 1, 2, 3]])
def test_bondFixer_wrong_size_raises(tmp_path, bond_fixer):
    with pytest.raises(ValueError, match="2 or 3 atom indices"):
        water().toGJF(str(tmp_path / "w.gjf"), zmatrix=True, bondFixer=bond_fixer)


@pytest.mark.parametrize("bond_fixer", [[0, 3], [-1, 0]])
def test_bondFixer_index_outside_molecule_raises(tmp_path, bond_fixer):
    with pytest.raises(ValueError, match="outside the molecule"):
        water().toGJF(str(tmp_path / "w.gjf"), zmatrix=True, bondFixer=bond_fixer)


@pytest.mark.parametrize("bond_fixer", [[1, 1], [0, 1, 1], [2, 0, 2]])
def test_bondFixer_same_atom_twice_raises(tmp_path, bond_fixer):
    with pytest.raises(ValueError, match="different atoms"):
        water().toGJF(str(tmp_path / "w.gjf"), zmatrix=True, bondFixer=bond_fixer)


def test_bondFixer_two_atoms_keeps_original_output(tmp_path):
    """Regression: Z-matrix rows written by the code before the 3-atom option (main, 0ece191)."""
    mol = Molecule()
    for symbol, x, y, z in [("C", -3.891, 0.484, 0.0), ("H", -3.505, 0.967, 0.872),
                            ("H", -4.961, 0.518, 0.019), ("H", -3.567, -0.536, -0.016),
                            ("O", -3.414, 1.158, -1.168), ("H", -3.760, 0.723, -1.951)]:
        mol.addAtom(symbol, x, y, z)
    out = tmp_path / "methanol.gjf"
    mol.toGJF(str(out), zmatrix=True, bondFixer=[4, 5])
    lines = out.read_text().splitlines()
    start = lines.index("0 1") + 1
    expected = [
        "O",
        "H 1 0.960224",
        "C 1 1.430395 2 109.403934",
        "H 1 2.050942 2 138.842891 3 0.059604",
        "H 2 2.316317 3 27.436027 4 -124.915828",
        "H 3 1.070342 4 109.479975 5 -119.934836",
    ]
    assert [" ".join(line.split()) for line in lines[start:start + 6]] == expected


def test_bondFixer_three_atoms_sets_zmatrix_order(tmp_path):
    out = tmp_path / "w.gjf"
    water().toGJF(str(out), zmatrix=True, bondFixer=[1, 2, 0])
    lines = out.read_text().splitlines()
    charge_line = lines.index("0 1")
    symbols = [lines[charge_line + k].split()[0] for k in (1, 2, 3)]
    assert symbols == ["H", "H", "O"]
    # third row: bonded to Z-matrix atom 1 (input atom 1), angle with atom 2 (input atom 2)
    third = lines[charge_line + 3].split()
    assert third[1] == "1" and third[3] == "2"


def test_bondFixer_puts_fixed_atoms_first(tmp_path):
    out = tmp_path / "w.gjf"
    water().toGJF(str(out), zmatrix=True, bondFixer=[2, 0])
    lines = out.read_text().splitlines()
    charge_line = lines.index("0 1")
    assert lines[charge_line + 1].split()[0] == "H"
    assert lines[charge_line + 2].split()[0] == "O"


# --- electric field (backlog items 5 and 6) ---

def test_field_adds_field_read_and_nosymm(tmp_path):
    out = tmp_path / "w.gjf"
    water().toGJF(str(out), zmatrix=True, EField=[0.001, 0.0, 0.0])
    route = route_line(out.read_text())
    assert "Field=Read" in route
    assert "NoSymm" in route


@pytest.mark.parametrize("keyword", ["nosymm", "NOSYMM", "Symmetry=None"])
def test_field_does_not_repeat_nosymm(tmp_path, keyword):
    out = tmp_path / "w.gjf"
    water().toGJF(str(out), addKeywords=keyword, zmatrix=True, EField=[0.001, 0.0, 0.0])
    assert "NoSymm" not in route_line(out.read_text())


def test_no_field_no_nosymm(tmp_path):
    out = tmp_path / "w.gjf"
    water().toGJF(str(out))
    route = route_line(out.read_text())
    assert "NoSymm" not in route
    assert "Field=Read" not in route


def test_field_written_in_scientific_notation(tmp_path):
    out = tmp_path / "w.gjf"
    water().toGJF(str(out), zmatrix=True, EField=[1.0e-4, -2.5e-9, 0.0])
    last = [line for line in out.read_text().splitlines() if line.strip()][-1]
    assert last.split() == ["1.00000000e-04", "-2.50000000e-09", "0.00000000e+00"]


@pytest.mark.parametrize("field", [[0.001], [0.001, 0.0], [0.001, 0.0, 0.0, 0.0]])
def test_field_wrong_size_raises(tmp_path, field):
    with pytest.raises(ValueError, match="3 components"):
        water().toGJF(str(tmp_path / "w.gjf"), EField=field)


# --- no side effects on the caller's molecule ---

def test_toGJF_does_not_modify_molecule(tmp_path):
    mol = water()
    before = [(a.getAtomicSymbol(), a.getX(), a.getY(), a.getZ()) for a in mol]
    mol.toGJF(str(tmp_path / "w.gjf"), charge=1, multiplicity=2, zmatrix=True, bondFixer=[2, 0])
    after = [(a.getAtomicSymbol(), a.getX(), a.getY(), a.getZ()) for a in mol]
    assert after == before
    assert mol.getCharge() == 0
    assert mol.getMultiplicity() == 1


def test_toGJF_still_writes_requested_charge_and_multiplicity(tmp_path):
    out = tmp_path / "w.gjf"
    water().toGJF(str(out), charge=1, multiplicity=2)
    assert "1 2" in out.read_text().splitlines()


def test_cartesian_field_has_no_zmatrix_warning(tmp_path, capfd):
    """Item 4: Cartesian + field is valid (NoSymm keeps the input frame); no Z-matrix warning."""
    water().toGJF(str(tmp_path / "w.gjf"), addKeywords="Opt", EField=[0.001, 0.0, 0.0])
    assert "zmatrix" not in capfd.readouterr().out


# --- bug 3: the extension is taken from the file name only, never from a folder name ------------

@pytest.mark.parametrize(("given", "written"), [
    ("sub.dir/water", "sub.dir/water.gjf"),
    ("water", "water.gjf"),
    ("water.com", "water.com"),
    ("water.txt", "water.gjf"),
])
def test_toGJF_output_path(tmp_path, given, written):
    (tmp_path / "sub.dir").mkdir()
    water().toGJF(str(tmp_path / given))
    assert (tmp_path / written).exists()
    assert sorted(p.name for p in tmp_path.rglob("*") if p.is_file()) == [written.split("/")[-1]]


@pytest.mark.parametrize(("given", "written"), [
    ("sub.dir/water", "sub.dir/water.xyz"),
    ("water", "water.xyz"),
    ("water.xyz", "water.xyz"),
    ("water.txt", "water.xyz"),
])
def test_toXYZ_output_path(tmp_path, given, written):
    (tmp_path / "sub.dir").mkdir()
    water().toXYZ(str(tmp_path / given))
    assert (tmp_path / written).exists()


def test_chk_line_follows_the_output_path(tmp_path):
    (tmp_path / "sub.dir").mkdir()
    water().toGJF(str(tmp_path / "sub.dir" / "water"))
    text = (tmp_path / "sub.dir" / "water.gjf").read_text()
    assert f"%chk={tmp_path}/sub.dir/water.chk" in text
