# MoleKing — performance and memory audit (2026-11-26, branch `Revision`)

All changes are uncommitted on `Revision`. The object model and the Python API are unchanged, except
for the behaviour changes listed in section 3, which you approved.

## 1. How it was investigated

| Tool | What it checks | Files |
|---|---|---|
| `bench.py time` | time of every public operation at 30 / 300 / 3000 atoms, plus every test log | `baseline_time.json`, `final_time.json`, `final_time.txt` |
| `bench.py leak` | resident memory (RSS) after 1000 repeated calls of each operation | `baseline_leak.json`, `final_leak.json` |
| `leak_probe.py` | RSS after 250…2000 G16 parses (does growth scale with calls?) | — |
| AddressSanitizer + UBSan (`build_asan.sh`, `run_exercise.sh`) | out-of-bounds reads, use-after-free, undefined behaviour, leaks | `baseline_exercise.txt`, `final_exercise.txt` |
| `exercise.py` | calls every public function, plus 27 edge cases, each in its own process | — |
| valgrind/callgrind | where the instructions go inside one G16 parse | — |
| `compare_transforms.py`, Z-matrix file comparison | new results equal to the original build | — |

Molecules used: water boxes (3.1 Å grid) and zig-zag alkanes CₙH₂ₙ₊₂, up to 3000 atoms.
Original build kept in `baseline_so/` for comparison.

## 2. Result in one paragraph

**No memory leaks.** MoleKing's own code leaked nothing in any test: RSS stays flat over thousands of
calls, and LeakSanitizer only reports pybind11's one-time import records, which is normal.
**Cost.** One root cause, a periodic table rebuilt about 500 map insertions at a time, for every atom and every atom
pair, made bond detection (and everything built on it, including the Z-matrix writer) take about 3 s for 300 atoms and an
estimated 300 s for 3000 atoms. Now it takes 0.2 ms and 15 ms.
**Memory safety.** Sixteen ways to read invalid memory or crash Python were found and closed, the most
serious being `a = mol[0]` going stale (pointing to freed memory) after `mol.addAtom(...)`.

## 3. Changes

### 3.1 One shared periodic table (`PeriodicTable.hpp/.cpp`, `AtomicScale.cpp`, `pov`, G16/ORCA readers)
- **What:** `PeriodicTable::shared()` builds the table once, on first use, and every later call reuses it. Lookups are `const` and use
  `map::find`. Unknown symbol or atomic number raises `ValueError`. Symbols are matched regardless of case
  (`'BR'` → `'Br'`).
- **Why:** every `Atom` built two tables (≈1000 map insertions), `getBonds` built one per atom pair, every
  G16/ORCA reader and `PovRay` built one. Callgrind: half of a G16 parse was table construction.
  The old `map[...]` lookup also inserted unknown keys silently, so `Atom('Xx')` became Z = 0, mass 0.
- **Improves:** building a 3000-atom molecule 419 → 4.4 ms; Psi4 read 11.5 → 0.38 ms; G16 reads 2–3×.
  **Bug fixed on the way:** Psi4 prints `BR`; those bromine atoms had Z = 0 and mass 0 (test molecule
  618.7 g/mol instead of ≈938). The Psi4 test expectation changed from `BR_{4}` to `Br_{4}`.
- **Fixed after review:** the one lowercase table key (`dice_ghost_label`) stays usable (an exact key match
  is tried first); `removeElement('CL')` / `('cl')` now remove chlorine (symbols are compared normalised).

### 3.2 Topology stored as indices; cheap bond search (`Molecule.hpp/.cpp`)
- **What:** bonds/angles/dihedrals are `vector<vector<int>>`. `getBonds` copies x, y, z and
  `VDWRatio·r` into arrays once and compares squared distances. `doIRC()` was removed from the Z-matrix
  writer, which uses only the atom order.
- **Why:** each bond/angle/dihedral also stored a geometry object (with trigonometry) that nothing ever read,
  and each pair test copied vectors and strings.
- **Improves:** bonds 300 atoms 2.99 s → 0.21 ms, 3000 atoms ≈300 s (estimated) → 15 ms; dihedrals 3000 atoms
  → 67 ms; `toGJF(zmatrix=True)` 300 atoms 3 s → 1.3 ms. Results are identical: checked against an
  independent Python bond oracle and the original lists, the toGJF output is byte-identical to the original in 16 files, and
  the independent review found identical bonds/angles/dihedrals for 30 random 60-atom molecules (≈129k
  dihedrals). The only difference: a pair placed *exactly* at the cut-off can be decided differently
  (floating-point rounding), which never happens for real geometries.
- **Fixed after review:** the bond/angle/dihedral cache is now cleared whenever atoms are added,
  removed or reordered (before, `getIRCBonds()` could return bonds of an older atom list).

### 3.3 `Point` stores Cartesian coordinates only (`Geometry.hpp/.cpp`, `AtomicScale.cpp`)
- **What:** spherical coordinates are computed when asked for; translation is an addition; rotation uses the
  same Rodrigues matrix written with doubles; `Atom/ChargePoint.getX/Y/Z` read the value directly.
- **Why:** every move recomputed r, θ, φ (trigonometry and heap vectors) and built a 4×4 `Matrix`
  of `vector<vector>` per atom.
- **Improves:** translation / spin / moveMassCenter / alignBond / alignMolecule at 3000 atoms: 25–75× faster.
  Coordinates bit-identical to the original build.
- **Bugs fixed on the way:** `setCoord('q', …)` called `exit()` (closed Python) → now `ValueError`;
  `Point()` was uninitialised (returned leftover memory) → now (0, 0, 0);
  `toSpherical` folded y < 0 onto y > 0 (φ = acos…; (1, −1, 0) → φ = 45° instead of 315°, round trip gave
  (1, +1, 0)) → φ = atan2(y, x) in [0°, 360°), same values as before for y ≥ 0.

### 3.4 Shared atoms (`Molecule.hpp/.cpp`, `main.cpp`)
- **What:** `Molecule` stores `vector<shared_ptr<Atom>>`; Python `Atom` objects co-own the atom; copying a
  molecule copies its atoms; `mol[i]` accepts negative indices like a list and raises `IndexError` out of
  range; iteration goes through `mol[i]`.
- **Why:** `mol[i]` returned the address of an element of a `std::vector`; when the vector grew
  (`addAtom`) or shifted (`removeAtom`) the Python object pointed to freed or wrong memory, so edits were lost
  or corrupted other data (ASan: heap-use-after-free). `mol[10]` and `mol[-1]` read past the end.
- **Improves:** safety. In-place editing (`mol[0].setX(1.0)`) is kept and now always reaches the molecule;
  an atom removed from a molecule remains a valid stand-alone atom.
- **Cost:** returning an atom to Python is ≈30 % slower (8.3 vs 6.2 ms to iterate 3000 atoms), and `copy()`
  of 3000 atoms 0.29 → 0.61 ms (each atom is now a separate allocation).

### 3.5 Bounds and empty-molecule checks (`Molecule.cpp`, `Matrix.cpp`, `SupraMolecule.cpp`)
- **What:** `bondLength`, `valenceAngle`, `torsion`, `alignBond`, `removeAtom`, `getChargePointsObj`,
  `Matrix.elem`, `Matrix[i]`, `SupraMolecule.getMolecule` raise `IndexError` for bad indices; `RMSD` of
  molecules with different atom counts raises `ValueError`; `str(Molecule())` and
  `toGJF(zmatrix=True)` on an empty molecule no longer segfault.
  **Fixed after review:** `SupraMolecule.addAtomToMolecule`, `removeAtom(i, j)`, `removeElement(i, …)` and
  `removeMolecule(i)` also check the molecule index.
- **Improves:** under ASan/UBSan, all 41 exercise cases end either normally (25) or with a clear Python exception (16).
  Before: 10 invalid-memory reports (8 reads past the end, 2 use-after-free), 2 segfaults, 1 interpreter
  exit, and 3 silent errors (unknown element ×2, `removeAtom` past the end).

### 3.6 Non-element labels in ORCA / Psi4 outputs (`AtomicScale`, `OrcaProcess.cpp`, `Psi4Process.cpp`) — after review
- **What:** the ORCA and Psi4 readers turn labels that are not elements into placeholder atoms
  (`Atom::placeholder`: Z = 0, mass 0, radius 0, symbol = the printed label), your choice.
- **Why:** with unknown symbols raising `ValueError` (3.1), outputs containing an ORCA point charge (`Q`),
  an ORCA dummy atom (`XX`) or Psi4 ghost atoms (`Gh(HE)`, `Gh(H)`) no longer loaded. G16 was not affected
  (ghosts keep their real Z; dummies are not listed).
- **Improves:** these outputs load again, with the same atom numbering as the program's output and correct mass.
  Three real outputs were added as tests (`tests/MK_orca_pointcharge.out`, `MK_orca_dummy.out`,
  `MK_psi4_ghost.out`). `Atom('Q', …)` written in your own code still raises.

## 4. Behaviour changes you will notice
1. `Atom('Xx', …)`, `Atom(200, …)`, `addAtom('Qq', …)` → `ValueError` (before: silent Z = 0). Output readers
   keep non-element labels as placeholder atoms (3.6).
2. Element symbols are case-insensitive and stored normalised (`'BR'`, `'br'` → `'Br'`).
3. `mol[-1]` is the last atom; `mol[len(mol)]` → `IndexError`.
4. An `Atom` taken from a molecule stays linked to it after `addAtom`/`removeAtom`; after `removeAtom` it is a
   stand-alone atom.
5. Bad indices → `IndexError` / `ValueError` instead of garbage or a crash.
6. `Point(...).getCoords('s')` gives φ in [0°, 360°) also for y < 0. Because spherical values are now
   computed from x, y, z, a point given in spherical coordinates returns them up to rounding
   (`Point(2, 30, 45, 's')` → θ = 29.999999999999993), and changing θ of a point on the z axis
   (where φ is undefined) uses φ = 0.
7. `Molecule` no longer has `__iter__`; `for a in mol` still works (through `mol[i]`), but
   `isinstance(mol, collections.abc.Iterable)` is now False.

## 5. Not changed (open issues found during the audit)
- `SupraMolecule` iteration (`for mol in supra`) has the same stale-reference problem for whole molecules.
- `getIRCBonds/Angles/Dihedrals` cache is not cleared by `addAtom`/`removeAtom`/`removeElement`
  (stale topology until `setVDWRatio` is called).
- `RMSD` moves the calling molecule's mass centre (side effect) and does no rotational fit.
- `Molecule.copy()` does not copy charge and multiplicity.
- `getMassCenter` truncates to 6 decimals (`floor(x·1e6)/1e6`).
- Python bindings without the C++ default arguments: `Molecule.getMolecule`,
  `SupraMolecule.moveMassCenter`, `SupraMolecule.moveTail`.
- G16 reader: about 20 substring searches per log line (≈30 % of a parse after the fixes); linear, left as is.
- `.at()` errors read `vector::_M_range_check: …` (correct `IndexError`, technical text).

## 5b. Review findings deferred (minor)
- Molecule has no move constructor: returning a Molecule by value (readers, `SupraMolecule` storage) copies
  its atoms (correct, slightly slower; atoms taken while iterating a SupraMolecule detach after `addMolecule`).
- `normalizeSymbol` should cast to `unsigned char` before `toupper` (undefined for non-ASCII input).
- `toGJF` bondFixer error message on an empty molecule shows a huge number (unsigned underflow).
- `Point.setCoords([1.0])` and `Vector3D([1.0])` read past the end of the short list (pre-existing).

## 6. How to reproduce
```bash
cd perf_audit
./rebuild.sh                                   # build working tree into mk-dev
micromamba run -n mk-dev python bench.py time out.json
PYTHONPATH=$PWD/baseline_so micromamba run -n mk-dev python bench.py time base.json   # original build
./build_asan.sh /tmp/asan && ./run_exercise.sh /tmp/asan
micromamba run -n mk-dev python -m pytest -q ../tests/
```

## 7. Tests added
`test_periodic.py` (10), `test_topology.py` (6), `test_point.py` (12), `test_atom_refs.py` (11),
`test_bounds.py` (15), plus 5 review-fix tests in `test_periodic.py`/`test_topology.py` and 4 in `test_reader_labels.py`:
64 tests; full suite 151 passed. Under the ASan/UBSan debug build, 149/151 pass (the 2 wall-clock
performance tests are too strict for a debug + sanitizer build), with 0 sanitizer errors.

## 8. Independent review
A separate reviewer (fresh context) checked the whole change set: verdict "ready with fixes". The critical
finding (3.6) and three important ones (lowercase table key, `removeElement` case, `SupraMolecule`
indices) and the stale topology cache were fixed test-first; minor items are listed in 5b.

## 9. Round 2 (2026-11-30): backlog items worked one by one with your approval

| Item | What changed | Why | Impact |
|---|---|---|---|
| B-32 | Element symbols: only leading spaces and trailing line endings are trimmed; any other non-letter raises `ValueError`; messages quote the input as typed | A Python escape typo (`'\ti'` meant Ti) must never become another element (it would have been iodine) | Safety; no speed change |
| B-26 | `getMassCenter` returns full precision | It was cut to 6 decimals with `floor`, leaving `moveMassCenter` up to 1e-6 Å off target | Precision |
| B-38 | G16 reader: text after the last termination is not a link unless it starts a Gaussian step; missing geometry/orbitals give `RuntimeError` | All 48 logs from the cluster (job-script footer) crashed Python with a segfault, also in `lab` | Logs readable; no crash |
| B-28 | G16 reader: 20 → 13 searches per line, empty lines skipped | Unused, duplicate and option-disabled searches ran on every line | ~24 % faster parse; identical results on 57 logs |
| B-25 | `copy()` is a full copy | Charge and multiplicity were dropped | Correctness |
| B-34 | No atoms: `getMassCenter` raises instead of NaN; index messages "(N atoms)" | NaN silently moved charge points; message showed 18446744073709551615 | Correctness |
| B-35 | `Vector3D` / `Point.setCoords` / `Quaternion` require 3 coordinates | Shorter lists made the code read memory past their end | Safety |
| B-36 | Safe `Molecule.__iter__`; huge index → `IndexError` | `isinstance(mol, Iterable)` was False after the shared-atom change | Compatibility |
| B-33 | `getCoords('s')` rounded to 1e-10 | Spherical input came back as 29.999999999999993 | Clean values |
| B-24 | `RMSD`: unweighted Kabsch best fit, no reflections, no side effects | It moved the calling molecule and did no rotational fit (same molecule rotated 90° gave 1.07 Å) | Correct structural RMSD (matches numpy Kabsch to 2e-15) |
| B-27 | `Molecule.getMolecule()` default `symbol=False` | Binding lacked the C++ default | Convenience |
| B-40a | `alignMolecule(axis)`: centred PCA; charge points rotate | Its axis depended on the molecule's position | Correct alignment |
| B-40b | New `standardOrientation()` (mass-based, z longest / y middle / x shortest) | No reference-free orientation existed (the PCA alignment left identical molecules 2.4 Å apart) | Any orientation → identical coordinates (1e-8) for 7 molecule types |
| B-29 | Index errors name function, index, range and 0/1-based counting | `vector::_M_range_check` texts | Readability |

Not changed: B-30 (closed, no change), B-31 and B-41 (backlog), SupraMolecule items (B-23, B-27 part) wait for its redesign; B-39 (targeted G16 reader) designed with B-14…20.
Tests: 235 pass (`tests/`), 0 sanitizer errors in the full suite.

## 10. Bug round (2026-11-30)

| Item | Bug (confirmed by running) | Fix | Tests |
|---|---|---|---|
| B-43 | OH⁻ log read as charge +1 (charge taken as one character at a fixed column; last `Charge =` line = a fragment in counterpoise jobs) | Whole integers from the first line starting with ` Charge =`, prefix check only until found | test_g16_charge.py (anion, cation, counterpoise, two-digit) |
| B-44 | `getEnergy()`: MP3 garbage (2e257), MP4 0.0, CCSD/CCSD(T)/QCISD(T)/CISD = HF energy, double hybrids = SCF part only | Highest-level total present in the link; patterns read once over the link text with forward `find` (`rfind` doubled the parse time) | test_g16_energies.py: 9 g16 logs = Gaussian archive totals (1e-7) |
| B-45 | `toGJF('sub.dir/water')` wrote `sub.gjf` | Extension only from the file-name part | test_input.py |
| B-46 | `getH/getG/getS` returned 0.0 without `thermoAsw` | `RuntimeError` (not read / no frequency job) | test_g16_thermo.py |
| B-47 | `a != b` True for identical atoms (binding typo); exact-bit equality; ordering by covalent radius | `!=` fixed; equality within 1e-10 Å; ordering by atomic number | test_atom_compare.py |
| B-48 | `v / 2`, `2 * v`, `-v` failed (Python 2 operator name, missing bindings) | `__truediv__` (ZeroDivisionError on 0), `__rmul__`, `__neg__` | test_vector_ops.py |

G16 reader outputs identical on the 57-log corpus after each step; parse time 0.152 s (0.144 s after B-28; +5 %).
288 tests pass; 0 sanitizer reports in the full suite.

## 11. Targeted G16 reader (B-39, 2026-11-30)

**What:** the log is read once; each link is an offset range in that text (no copy per link, no copy into
a stream). Each quantity is found with one search over the selected link instead of ~13 searches on every
line: forward/first for route, charge/multiplicity, basis, convergence warning and point charges;
backward/last (Boyer-Moore-Horspool on the reversed text) for energy, geometry, dipole, orbitals, date and
thermochemistry; backward to a block, then every line in it, for excited states and NLO tables; all
occurrences (forward) for vibrational frequencies. The sub-parsers are unchanged.

**Validation:** 82 links (6 test-set G16 logs, 48 cluster logs, 7 new jobs: opt, TD, opt+TD, NoSymm,
point charges, UHF opt+freq, HPModes; energy, charge and counterpoise logs) × up to 141 values each
(every NLO frequency/orientation/unit, every transition, thermochemistry, orbitals, dipole components):
identical, except 8 values in 2 open-shell links where the old reader dropped a one-line beta occupied
block (new values match the log). ASan/UBSan: 0 reports.

| Case | Before | After |
|---|---|---|
| 78 logs, default options | 0.160 s, 15.4 MB | 0.082 s, 13.6 MB |
| 78 logs, all options | 0.164 s, 16.0 MB | 0.089 s, 14.3 MB |
| 64 MB ASEC log | 1.51 s, 204 MB | 0.61 s, 76 MB |
| same, `cpAsw=True` (750 000 point charges) | 2.07 s, 448 MB | 2.12 s, 321 MB (time in the unchanged point-charge sub-parser, B-50) |

Found on the way: B-49 (`Freq=HPModes` duplicates every frequency), B-50 (point-charge sub-parser).
