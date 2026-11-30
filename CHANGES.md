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

## 2026-11-30 — Performance and memory audit, round 2 (backlog items, one by one)

**Objective:** Implement the approved audit backlog items, one topic at a time (proposal, code plan, approval, test-first implementation). Full detail: perf_audit/CHANGES_PERFORMANCE.md, section 9.

**Scope:** src/chemicalUnits (PeriodicTable, Molecule); src/myMath (Geometry, Vectors, Matrix); src/outputProcess/G16Process.cpp; src/main.cpp; new tests test_g16_robust, test_g16_reader, test_rmsd, test_align, test_standard_orientation and test_messages (plus MK_footer.log, MK_popnone.log). SupraMolecule deliberately untouched (user will redesign it).

**Changes:**
- B-32: strict symbol trimming (no guessing past typos).
- B-26: full-precision mass centre.
- B-38: G16 reader crash fixed. A cluster job-script footer was read as a fake link; all 48 cluster logs segfaulted, also in lab.
- B-28: fewer per-line searches in the G16 reader (~24% faster, identical output on 57 logs).
- B-25: full copy().
- B-34/B-35: clear errors instead of NaN, and no reads past short lists.
- B-36: safe iteration.
- B-33: spherical values rounded to 1e-10.
- B-24: RMSD is unweighted Kabsch, with no side effects.
- B-27: getMolecule default argument.
- B-40a: alignMolecule uses centred PCA and moves charge points.
- B-40b: new standardOrientation() (mass-based; z longest, y middle, x shortest).
- B-29: readable index errors.

**Validation:**
- 235 tests pass.
- 0 sanitizer errors in the full suite.
- G16 reader output identical on 57 logs (48 real cluster logs and test logs).
- RMSD equals numpy Kabsch to 2e-15 over 300 random cases.
- standardOrientation gives identical coordinates for 50 random orientations of 7 molecule types.

**Status:** Done, not committed.

**Open issues:**
- B-30: closed, no change.
- B-31 (move constructor) and B-41 (possible 0/0 in getRotationMatrix) remain in the backlog.
- SupraMolecule items (B-23, part of B-27) wait for the redesign.
- B-39: targeted G16 reader to be designed together with B-14 to B-20.
- B-37: program-specific atom-label conventions.

## 2026-11-30 — Bug round B-43…B-48

**Objective:** Fix six confirmed bugs, each with a plan approved by the user and test-first implementation. Details: perf_audit/CHANGES_PERFORMANCE.md, section 10.

**Scope:** src/outputProcess/G16Process.cpp and G16Process.hpp; src/chemicalUnits/Molecule.cpp; src/chemicalUnits/AtomicScale.cpp; src/main.cpp; tests test_g16_charge, test_g16_energies, test_g16_thermo, test_atom_compare, test_vector_ops and test_input, plus 12 small G16 logs in tests/.

**Changes:**
- B-43: G16 charge and multiplicity read as whole integers from the first ' Charge =' line (OH- was read as +1).
- B-44: getEnergy returns the highest-level total, in this order: CCSD(T)/QCISD(T), then CCSD/QCISD/CISD, MP4, MP3, MP2, double hybrid, SCF. Previously MP3 gave garbage, MP4 0.0, CC/CI the HF energy, and double hybrids the SCF part.
- B-45: toGJF and toXYZ take the extension from the file name only.
- B-46: thermochemistry getters raise instead of returning 0.0.
- B-47: Atom != is fixed (it was bound to ==); equality within 1e-10 Angstrom; ordering by atomic number. User decisions.
- B-48: Vector3D: v/x, 2*v and -v are implemented; division by zero raises ZeroDivisionError.

**Validation:**
- 288 tests pass.
- 0 sanitizer reports.
- Nine correlated-method energies equal Gaussian's archive totals to 1e-7.
- G16 corpus outputs (57 logs) identical after each step.

**Status:** Done, not committed.

**Open issues:**
- Composite methods (G4, CBS) and MP5 energies are not covered by B-44.
- Suggested next block: G16 reader fields B-14 to B-20, and targeted reader B-39.

## 2026-11-30 — B-39 targeted G16 reader (experiment, kept)

**Objective:** Make G16LOGfile faster and lighter by searching each quantity once (first or last occurrence) instead of scanning every line for every pattern. Kept only if results are identical and it is faster or lighter (user's condition). Details: perf_audit/CHANGES_PERFORMANCE.md, section 11.

**Scope:** src/outputProcess/G16Process.cpp and G16Process.hpp (detectLink, readLOGFile, setEnergies, constructor); tests/test_g16_reader_jobs.py and 7 small g16 logs (tests/MK_reader_*.log); perf_audit scripts g16_full_snapshot.py, g16_pattern_survey.py and g16_bench*.py.

**Changes:**
- Log read once; links stored as offset ranges.
- Grouping, as confirmed by the user:
  - forward-first: route, charge/multiplicity, basis, convergence warning, point charges;
  - backward-last: energy, geometry, dipole, orbitals, date, thermochemistry;
  - backward block, then all lines: excited states, NLO tables;
  - all occurrences: vibrational frequencies.
- Sub-parsers unchanged.

**Validation:**
- 82 links, up to 141 values each, identical to the previous build, except 8 values in 2 open-shell links where the old reader dropped one-line beta blocks (the new values match the log).
- ASan/UBSan: 0 reports.
- 298 tests pass.
- Speed: 78 logs 0.160 s -> 0.082 s; 64 MB log 1.51 s / 204 MB -> 0.61 s / 76 MB.

**Status:** Done, kept, not committed.

**Open issues:**
- B-49: Freq=HPModes duplicates vibrational frequencies.
- B-50: point-charge sub-parser slow for 750000 charges.
- B-14 to B-20: reader fields still on hold.
