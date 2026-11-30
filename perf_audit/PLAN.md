# MoleKing Performance and Memory-Safety Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Remove the measured cost hot spots and the memory-safety defects of MoleKing without changing its object model or Python API (except the behaviour changes listed below).

**Architecture:** Same classes, same files. One shared read-only `PeriodicTable`; topology (bonds/angles/dihedrals) stored as atom indices only; `Point` stores Cartesian coordinates only; `Molecule` owns its atoms through `std::shared_ptr<Atom>` so Python `Atom` objects obtained from a molecule never dangle; every index is bounds-checked.

**Tech Stack:** C++17, pybind11 (vendored), Eigen (vendored), CMake, pytest; env `mk-dev`.

**Spec:** user request of 2026-11-26 (investigate and fix cost and memory problems, keep the OO "molecule you transform" philosophy, ask before big changes) + investigation results in `perf_audit/baseline_*.{json,txt}` + user decisions below.

## Global Constraints

- Keep every public Python name, argument name and default; keep in-place editing (`mol[0].setX(1.0)` changes `mol`).
- Behaviour changes approved by the user (2026-11-26): unknown element symbol/number → `ValueError`; `mol[-1]` = last atom (Python-list semantics); atoms held through shared ownership ("shared atoms"); bad indices → `IndexError` instead of invalid memory reads.
- Consequence to report to the user: element symbols are matched case-insensitively and stored normalised (`'BR'` → `'Br'`); the Psi4 test string changes from `BR_{4}` to `Br_{4}`.
- No new external libraries. C++17.
- No git commits (user commits after manual testing). Build: rsync the tree (excluding build, *.egg-info, .git, .claude, perf_audit) to the scratchpad and `pip install .` into `mk-dev`.
- Every task: failing test first, then the fix, then full suite (`micromamba run -n mk-dev python -m pytest -q -p no:cacheprovider tests/`) green; show the diff to the user and wait before the next task.
- Short comments explaining each non-obvious line (the user must understand every line).

## Review Focus

1. G16 logs whose orientation tables contain ghost/dummy atoms (atomic number 0 or -1, e.g. counterpoise jobs) would now raise in `Atom(int ...)` — a person expects such logs to keep loading. Task 1 generates a small g16 counterpoise log and checks; if ghosts appear with Z ≤ 0, stop and ask the user.
2. Lower/upper-case symbols from users and from Psi4 (`'cl'`, `'CL'`, `'BR'`) — expected to work as `Cl`, `Br` (Task 1 test).
3. Holding an atom across `addAtom`/`removeAtom`/`removeElement`/`copy` — expected to stay valid and, while in the molecule, to edit it (Task 4 tests).
4. Empty molecule passed to any method (str, toGJF z-matrix, getMassCenter, alignMolecule) — expected: no crash (Task 5 tests).
5. Topology results identical to the old code for normal molecules — checked against an independent pure-Python bond oracle (Task 2 test).

Not fixed here (reported to the user as open issues): `SupraMolecule` iteration has the same reference problem for molecules; `getIRC*` caches are not invalidated by `addAtom`/`removeAtom`; `RMSD` moves the calling molecule's mass centre (side effect); `Molecule.copy()` drops charge/multiplicity; `getMassCenter` truncates to 6 decimals; `getMolecule`/`SupraMolecule.moveMassCenter`/`moveTail` bindings lack the C++ default arguments; G16 per-line pattern scan (R5).

---

### Task 1: Shared PeriodicTable, validated and case-insensitive element lookup (R1, M5)

**Files:**
- Modify: `src/chemicalUnits/PeriodicTable.hpp/.cpp`, `src/chemicalUnits/AtomicScale.cpp` (both `Atom` constructors), `src/chemicalUnits/Molecule.cpp` (`getBonds`), `src/chemicalUnits/pov.cpp/.hpp`, `src/outputProcess/G16Process.hpp`, `src/outputProcess/OrcaProcess.hpp`
- Test: `tests/test_periodic.py` (new); `tests/test_output.py` (Psi4 string `BR_{4}` → `Br_{4}`)

**Interfaces:**
- Produces: `static const PeriodicTable& PeriodicTable::shared();` (built once, function-local static); `static string PeriodicTable::normalizeSymbol(const string&)` ("bR" → "Br"); all getters `const`, taking `const string&`; `getAtomicNumber` and `getSymbol` throw `invalid_argument` for unknown symbol / number (pybind11 → `ValueError`); `getAtomicMass`, `getCovalentRadii`, `getColor` use `find` and return 0.0 / "" when absent (no insertion into the maps).
- `Atom` constructors and all internal users call `PeriodicTable::shared()`; `mk.PeriodicTable()` in Python still constructs its own table.

- [ ] Step 1: tests — `Atom('Xx',0,0,0)` and `Atom(200,0,0,0)` raise `ValueError`; `Atom('BR',0,0,0).getAtomicSymbol() == 'Br'` and `getAtomicNumber() == 35`; `Atom('cl',0,0,0).getAtomicNumber() == 17`; Psi4 test molecule `getMM()` > 900 (Br masses now counted); `PeriodicTable().getAtomicNumber('C') == 6` still works.
- [ ] Step 2: run, confirm the new tests fail.
- [ ] Step 3: implement as in Interfaces.
- [ ] Step 4: generate `perf_audit/g16_cp/` water-dimer `HF/STO-3G Counterpoise=2` log locally; check `G16LOGfile` loads it. If it raises because of Z ≤ 0 atoms → stop, ask the user.
- [ ] Step 5: full suite green; bench: `Molecule.addAtom (build)` at N=3000 below 30 ms (baseline 415 ms).

### Task 2: Index-only topology and cheap bond search (R2, R3)

**Files:**
- Modify: `src/chemicalUnits/Molecule.hpp` (private `bonds`, `angles`, `dihedrals` become `vector<vector<int>>`), `src/chemicalUnits/Molecule.cpp` (`getBonds`, `getAngles`, `getDihedrals`, `getIRC*`, `writeGJF`)
- Test: `tests/test_topology.py` (new)

**Interfaces:**
- Consumes: `PeriodicTable::shared()` (Task 1).
- Produces: unchanged public `getIRCBonds/Angles/Dihedrals() -> vector<vector<int>>`, same order of entries as before.

- [ ] Step 1: tests — for a water box (90 atoms) and a zig-zag alkane (62 atoms) (generators as in `perf_audit/bench.py`), `getIRCBonds()` equals a pure-Python oracle: pairs `i<j` with distance ≤ `VDWRatio*(r_i+r_j)` (radii from `PeriodicTable().getCovalentRadii`), in `i`-then-`j` order; angle and dihedral lists equal the lists produced by the baseline build (stored in the test as expected values for a 5-atom and an 11-atom molecule).
- [ ] Step 2: run against current build — oracle tests pass (they document current behaviour), so additionally assert the perf target that fails now: `getIRCDihedrals()` on a 302-atom alkane in < 0.2 s (baseline 3.0 s).
- [ ] Step 3: `getBonds` copies x, y, z and `VDWRatio*radius` into four `vector<double>` once, then compares squared distance with squared cut-off; store `{i, j}` only. `getAngles/getDihedrals` keep their loops but read index vectors. Remove `this->doIRC()` from `writeGJF`.
- [ ] Step 4: full suite green; Z-matrix regression test (methanol, existing) still passes; bench: getIRCDihedrals alkane N=3000 recorded.

### Task 3: Cartesian-only Point and direct transforms (R4, M4)

**Files:**
- Modify: `src/myMath/Geometry.hpp/.cpp` (`Point`)
- Test: `tests/test_point.py` (new)

**Interfaces:**
- Produces: `Point` keeps only `x, y, z`; `getCoords('s')` computes `(r, θ, φ)` on demand with the existing `SphericalCoords` convention; `setCoords(v, 's')` and `setCoord('r'|'t'|'p', v)` convert through spherical and back; `translation` adds the vector; `rotationVector(angle_deg, axis)` applies the same Rodrigues matrix as today, written out with doubles; `setCoord` with an unknown name throws `invalid_argument`.

- [ ] Step 1: tests — `Point(1,2,3).getCoords('s')` equals `SphericalCoords(1,2,3,'c').toSpherical()`; `setCoord('r', 2.0)` doubles the distance from the origin keeping direction; `rotation3D(90, Vector3D([0,0,1]))` of (1,0,0) gives (0,1,0) within 1e-12; translation exact; `setCoord('q', 1.0)` raises `ValueError` (today: interpreter exits).
- [ ] Step 2: run, confirm the `setCoord('q')` test fails (process exit) and the rest pass.
- [ ] Step 3: implement as in Interfaces.
- [ ] Step 4: full suite green; bench: translation / spinMolecule at N=3000 recorded (baseline 4.2 ms).

### Task 4: Shared atoms in Molecule (M1)

**Files:**
- Modify: `src/chemicalUnits/Molecule.hpp/.cpp` (all `molecule[i].` → `molecule[i]->`), `src/main.cpp` (Atom holder, `__getitem__`, `__iter__`)
- Test: `tests/test_atom_refs.py` (new)

**Interfaces:**
- Produces: `typedef vector<shared_ptr<Atom>> AtomList;` deep-copying `Molecule(const Molecule&)` and `operator=(const Molecule&)` (new `Atom` objects, same values); `shared_ptr<Atom> Molecule::getAtomPtr(int index)` (accepts `-len <= index < len`, throws `out_of_range` otherwise → `IndexError`); `Atom& getAtomObj(int)` unchanged for C++ callers (now bounds-checked); `addAtom(Atom)` stores a copy (as today).
- Bindings: `py::class_<Atom, std::shared_ptr<Atom>>`; `__getitem__` → `getAtomPtr`; the `__iter__` binding is removed so Python iterates through `__getitem__` (stops at `IndexError`).

- [ ] Step 1: tests — `a=m[0]; [m.addAtom('H',i,0,0) for i in range(100)]; a.setX(5.0); m[0].getX()==5.0`; `a=m[1]; m.removeAtom(1); a.getX()` still the old value and `len(m)` decreased; `m[-1]` is the last atom; `m[3]` on 3 atoms raises `IndexError`; `c=m.copy(); c[0].setX(7.0)` leaves `m[0]` unchanged; `[a.getAtomicSymbol() for a in m]` lists all atoms; in-place `m[0].setAtomicCharge(0.5)` visible in `m[0]`.
- [ ] Step 2: run, confirm the reference and index tests fail.
- [ ] Step 3: implement as in Interfaces.
- [ ] Step 4: full suite green; `perf_audit/run_exercise.sh` cases `getitem ref after addAtom`, `iterator after addAtom`, `m[10]`, `m[-1]` no longer report ASan errors.

### Task 5: Bounds and empty-molecule checks (M2, M3)

**Files:**
- Modify: `src/chemicalUnits/Molecule.cpp` (`bondLength`, `valenceAngle`, `torsion`, `alignBond`, `removeAtom(int)`, `getChargePointsObj`, `RMSD`, `toStr`, `reorderMolecule`), `src/myMath/Matrix.cpp` (`element`, `getLine`), `src/chemicalUnits/SupraMolecule.cpp` (`getMolecule`)
- Test: `tests/test_bounds.py` (new)

**Interfaces:**
- Consumes: index check of Task 4 (`getAtomPtr` rule, non-negative only for C++ methods taking atom numbers).
- Produces: out-of-range atom / row / molecule indices → `IndexError`; `RMSD` with different atom counts → `ValueError`; `str(Molecule())` returns `"Molecule with no atoms, with charge 0 and multiplicity 1"`; `toGJF(zmatrix=True)` on an empty molecule writes an input with no atoms (same as Cartesian).

- [ ] Step 1: tests — one per case listed in Produces, plus `water().removeAtom(10)` raises `IndexError`.
- [ ] Step 2: run, confirm they fail. Cases that crash the interpreter today run in a subprocess through a helper `run_isolated(code: str) -> subprocess.CompletedProcess` in the test file, which asserts a clean Python exception in the child.
- [ ] Step 3: implement with `.at()` or an explicit check.
- [ ] Step 4: full suite green; `run_exercise.sh` (ASan build) shows no ASan/UBSan error and no `EXIT` for any case.

### Task 6: Verification and report

**Files:**
- Create: `perf_audit/CHANGES_PERFORMANCE.md`
- Data: `perf_audit/final_time.json`, `final_leak.json`, `final_exercise.txt`

- [ ] Step 1: rebuild into `mk-dev` and an ASan build; run `bench.py time`, `bench.py leak`, `run_exercise.sh`, full pytest.
- [ ] Step 2: write `CHANGES_PERFORMANCE.md`: one section per change (what, why with the measured root cause, what it improves with before/after numbers), behaviour changes, open issues (list in Review Focus).
- [ ] Step 3: CHANGES.md entry via project-log; show the user the summary; no commit.
