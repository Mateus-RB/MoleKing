# CHANGES

Dated log of full tasks on MoleKing: objective, scope, changes, validation, status and open issues.
Entries are added in order and older entries are not rewritten; follow-ups update the related entry.

## 2026-11-26 — EFIELD backlog items 22, 11, 3, 5, 6 and toGJF side effects

**Objective:** Implement EFIELD_BACKLOG items 22, 11, 3, 5 and 6, and remove toGJF side effects.

**Scope:** Git state; src/chemicalUnits/Molecule.cpp and Molecule.hpp; new tests/test_input.py.

**Changes:**
- (a) `git revert --quit` cleared the stale revert state (item 22).
- (b) Merged origin/ORCAlogfile into Revision, merge commit 0c822f4 (item 11). Adds the ORCALOGfile reader and fixes modHF IOp(3/76) strings.
- (c) toGJF validates bondFixer: empty, or 2 distinct in-range 0-based indices; otherwise ValueError (item 3).
- (d) toGJF validates EField: empty, or 3 components (item 3 family, validation of field input).
- (e) NoSymm is added to the route whenever EField is given, unless nosymm or symmetry=none is already present (item 5).
- (f) Field components are written in scientific notation with 8 decimals, e.g. 1.00000000e-04, replacing the 6-decimal fixed format (item 6). This changes the output of existing scripts; this was the user's choice.
- (g) toGJF now writes from an internal copy (private Molecule::writeGJF), so the caller's Molecule keeps atom order, charge and multiplicity.

**Validation:**
- 55 tests pass in mk-dev (38 existing + 17 new in tests/test_input.py).
- g16 HF/STO-3G water single point from a generated input: normal termination. Gaussian echoes "An electric field of 0.0010 -0.0000 0.0002" and prints input orientation only.

**Status:** Done, not committed (awaiting user approval).

**Open issues:**
- Gaussian echoes the field with only 4 decimals (relevant to item 16).
- G16 reader parses charge/multiplicity as one character, so charge -1 is read as +1.
- Z-matrix rows reference previous atoms by position, not by connectivity.
- Remaining backlog items: 1-2, 4, 7-10, 12-21.

## 2026-11-26 — EFIELD backlog items 1-2: three-atom frame and vector helpers; 3-atom bondFixer

**Objective:** Deterministic molecular frame for field protocols (backlog items 1 and 2), and a toGJF Z-matrix frame that matches it.

**Scope:** src/chemicalUnits/Molecule.cpp and Molecule.hpp; new src/myMath/Frame.cpp and Frame.hpp; src/main.cpp (bindings); CMakeLists.txt (Frame.cpp added to myMath); new tests/test_frame.py; tests/test_input.py.

**Changes:**
- (a) `Molecule.alignFrame(atom1, atom2, atom3, axis='z', plane='xz')`: atom1 moved to the origin, atom1->atom2 along +axis, atom3 in the plane on the positive side of the other in-plane axis. Charge points move too; bonds, angles and dihedrals are rebuilt. Returns the 3x3 rotation R (new = R*(old - r_atom1)). Raises ValueError for repeated or out-of-range atoms, collinear atoms, or a plane not containing the axis.
- (b) Module functions `MoleKing.rotateVector(R, v)` = R*v and `MoleKing.inverseRotateVector(R, v)` = R^T*v. Free functions chosen by the user; nothing stored in Molecule.
- (c) toGJF bondFixer accepts 2 or 3 distinct atoms, chosen by the user. With [a, b, c] the Z-matrix starts a, b, c, then the remaining atoms sorted by distance from a. The 2-atom behaviour is unchanged, as the user required.

**Validation:**
- 86 tests pass in mk-dev.
- Old vs new toGJF output identical (apart from the %chk path) for 16 files: water and methanol, bondFixer none or 2 atoms, Cartesian and Z-matrix. A regression test stores the old 2-atom output.
- g16 check: Gaussian Z-matrix with NoSymm puts atom 1 at the origin, atom 2 on +z, atom 3 in the xz plane with x>0. For methanol, toGJF(zmatrix=True, bondFixer=[4,5,0]) input orientation equals alignFrame(4,5,0,'z','xz') within 1.1e-6 Angstrom.

**Status:** Done, not committed (user commits after the full plan and manual testing).

**Open issues:** None new.

## 2026-11-26 — EFIELD backlog item 4 (Cartesian field optimisations) and backlog deferrals

**Objective:** Allow field optimisations in Cartesian coordinates (backlog item 4); record which backlog items are postponed.

**Scope:** src/chemicalUnits/Molecule.cpp; tests/test_input.py; EFIELD_BACKLOG.md.

**Changes:**
- (a) Removed the toGJF warning "Geometry Optimization with Electric field can only be applied to zmatrix" (user's choice). A comment in the code records why.
- (b) EFIELD_BACKLOG.md: items 7-10 deferred to a future G16InputFile class; item 12 deferred to a future OrcaInputFile class. The approved plan for G16LOGfile items 14-20 is written under section 4, with the user's decisions (failed/incomplete logs readable by the constructor; getImaginaryCount requires thermoAsw=True). Put on hold by the user.

**Validation:**
- g16 HF/STO-3G water Opt with Cartesian input, NoSymm and Field=Read (0.02 au along x): normal termination. Input orientation only; the same field printed at every step; best-fit rotation between the first and final geometries 0.026 deg (molecule not reoriented).
- New test test_cartesian_field_has_no_zmatrix_warning; 87 tests pass in mk-dev.

**Status:** Done, not committed.

**Open issues:**
- Gaussian prints the applied field with only 4 decimals ("An electric field of"), the only place in the log where it appears.
- Remaining backlog items: 13 (ORCA reader fields), 14-20 (on hold), 21.

## 2026-11-26 — Performance and memory-safety audit

**Objective:** Find and fix cost, memory-leak and memory-safety problems without changing MoleKing's object model. Full report: perf_audit/CHANGES_PERFORMANCE.md.

**Scope:** src/chemicalUnits (PeriodicTable, AtomicScale, Molecule, SupraMolecule, pov); src/myMath (Geometry, Matrix); src/outputProcess (G16, ORCA and Psi4 readers); src/main.cpp; tests test_periodic, test_topology, test_point, test_atom_refs, test_bounds, test_reader_labels and the 3 ORCA/Psi4 test outputs; task folder perf_audit/ (plan, ledger, benchmark and sanitizer scripts, baseline and final data).

**Changes:**
- Shared read-only PeriodicTable. Unknown elements raise ValueError; symbols are case-insensitive (Psi4 'BR' bromine had mass 0 before).
- Topology stored as indices with a cheap bond search; topology cache cleared on atom changes.
- Point stores Cartesian coordinates only; setCoord no longer exits Python; uninitialised Point() fixed; spherical phi uses atan2.
- Atoms shared via shared_ptr, so Python Atom handles never dangle; negative indices work as in Python lists.
- Bounds and empty-molecule checks in Molecule, Matrix and SupraMolecule.
- ORCA/Psi4 non-element labels (Q, XX, Gh(...)) read as placeholder atoms (Z=0, mass 0, label kept). User decisions.

**Validation:**
- No memory leaks found (RSS over thousands of calls; LeakSanitizer).
- 3000-atom bonds: ~300 s (estimated) -> 15 ms. Molecule build: 419 -> 4.4 ms. Transforms: 25-75x faster. G16 reads: 2-3x. Psi4 read: 31x.
- toGJF output and transformed coordinates identical to the original build.
- ASan/UBSan: 0 errors in the test suite and in 41 exercise cases.
- 151 tests pass.
- Independent review: "ready with fixes"; findings fixed.

**Status:** Done, not committed.

**Open issues:**
- SupraMolecule iteration: stale references.
- RMSD moves the calling molecule and does no fit.
- copy() drops charge and multiplicity.
- getMassCenter truncates to 6 decimals.
- Bindings without default arguments: getMolecule, SupraMolecule.moveMassCenter, moveTail.
- Minor review items listed in section 5b of perf_audit/CHANGES_PERFORMANCE.md.
