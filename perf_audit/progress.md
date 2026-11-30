# SDD ledger — plan: perf_audit/PLAN.md
Pre-flight: Task 1 -> Task 2: shared() produced in T1, consumed by getBonds in T2 — consistent.
Pre-flight: Task 4 -> Task 5: index rule (getAtomPtr, negative allowed) produced in T4; T5 uses non-negative checks for C++ atom-number methods — consistent (Python-list negatives only for __getitem__).
Ruling: no worktree, no commits, no task-start/task-done scripts — user rules: no git operation without approval, commit only after manual testing — cost if wrong: no per-task commit ranges; diffs shown from working tree instead.
Ruling: pause after each task to show the diff and wait — user CLAUDE.md overrides the skill's continuous execution — cost if wrong: slower run.
Task 1: complete (no commit; tests: micromamba run -n mk-dev python -m pytest -q -p no:cacheprovider tests/ → 97 passed). Ruling: ghost atoms — g16 Counterpoise=2 log lists all atoms with real Z, loads fine; Review Focus 1 closed — cost if wrong: logs with Z<=0 atoms would raise ValueError.
Task 2: Ruling: perf target moved from 300 to ~3000 atoms (Task 1 already made 300-atom dihedrals 9 ms) — bonds water box 3000 atoms < 0.2 s (now 0.73 s), toGJF zmatrix alkane 3000 atoms < 0.1 s (now 0.86 s) — cost if wrong: thresholds flaky on a slower machine.
Task 2: Ruling: removed the doIRC() rebuild inside alignFrame — topology is now index-only, a rotation cannot change it — cost if wrong: none (indices unchanged by rigid motion).
Task 2: complete (no commit; tests: micromamba run -n mk-dev python -m pytest -q -p no:cacheprovider tests/ → 103 passed; toGJF 16-file comparison identical)
Task 3: Ruling: SphericalCoords.toSpherical phi now atan2(y,x) mapped to [0,360) — old acos formula folded y<0 onto y>0 and on-demand spherical would otherwise lose user-given phi>180 — same values for y>=0; cost if wrong: scripts relying on the folded phi for y<0 get different (correct) values.
Task 3: Ruling: also fixed uninitialised Point() (returned leftover memory) and ChargePoint getters (same vector allocation as Atom) — found while implementing, same code path — cost if wrong: none.
Task 3: complete (no commit; tests: micromamba run -n mk-dev python -m pytest -q -p no:cacheprovider tests/ → 115 passed; transforms bit-identical to original build)
Task 4: Ruling: removeElement keeps the same shared atoms (filter) instead of re-adding copies — otherwise Python handles to kept atoms would silently detach — cost if wrong: none.
Task 4: Ruling: Molecule::getAtomObj now uses .at() (C++ callers get out_of_range instead of reading past the end) — plan item, done here — cost if wrong: none.
Task 4: complete (no commit; tests: micromamba run -n mk-dev python -m pytest -q -p no:cacheprovider tests/ → 126 passed; ASan cases getitem/iterator/m[10]/m[-1] clean; toGJF and transforms identical)
Task 5: Ruling: exercise.py 'SupraMolecule all' now passes explicit args to moveMassCenter/moveTail (bindings lack defaults — open issue) so the remaining Supra calls are exercised — cost if wrong: none.
Task 5: complete (no commit; tests: micromamba run -n mk-dev python -m pytest -q -p no:cacheprovider tests/ → 137 passed; run_exercise.sh on ASan build: 0 ASan/UBSan/crash/exit/MoleKing-leak, 25 OK + 16 clean Python exceptions)
Task 6: Ruling: bench leak showed G16 polar +1078 B/call once; leak_probe.py (250..2000 parses) shows flat +8 kB in the new build (original build fluctuates 0.7-2.4 MB without trend) — allocator noise, not a leak — cost if wrong: a slow leak in G16 parsing would go unnoticed.
Final: review verdict 'ready with fixes'. Final: Ruling: finding 6 (topology cache stale, alignFrame lost its incidental refresh) re-graded Minor->Important — a user calling getIRCBonds after addAtom+alignFrame gets wrong bonds — fixed in the fix pass by clearing the cache on atom-list changes — cost if wrong: none.
Final: fixed finding 2 (dice_ghost_label unreachable) — test_exact_lowercase_table_key_still_works RED→GREEN, suite 147/147
Final: fixed finding 3 (removeElement case-sensitive) — test_removeElement_ignores_case[CL,cl] RED→GREEN, suite 147/147
Final: fixed finding 4 (SupraMolecule unchecked indices) — test_supramolecule_*_out_of_range RED→GREEN (removeAtom case passed by chance before), suite 147/147
Final: fixed finding 6 (stale topology cache) — test_bonds_follow_added_atom / _removed_atom RED→GREEN, suite 147/147
Final: minor (deferred): 5 bond decision can differ from old code for pairs exactly at the cut-off (rounding of VDW*ri+VDW*rj vs VDW*(ri+rj)); irrelevant for real geometries
Final: minor (deferred): 7 Molecule has no move constructor/assignment (by-value returns and SupraMolecule reallocation deep-copy atoms)
Final: minor (deferred): 8 normalizeSymbol passes signed char to toupper/tolower (UB for non-ASCII input)
Final: minor (deferred): 9 on-demand spherical: Point(2,30,45,'s').getCoords('s') gives 29.999999999999993; phi lost on the z axis when changing theta
Final: minor (deferred): 10 bondFixer error message on empty molecule shows size()-1 underflow; getMassCenter NaN with only charge points (pre-existing)
Final: minor (deferred): 11 Point.setCoords([1.0]) and Vector3D([1.0]) read past the end (pre-existing)
Final: minor (deferred): 12 without __iter__: isinstance(mol, Iterable) is False; mol[2**40] raises TypeError
Final: Ruling: finding 1 (ORCA Q/XX and Psi4 Gh(...) logs fail to load) — user chose placeholder atoms (Z=0, mass 0, original label) created by the ORCA/Psi4 readers via Atom::placeholder; user code Atom('Q') still raises — test_reader_labels.py RED→GREEN (3 real ORCA/Psi4 outputs added to tests/), suite 151/151
Final: verification: ASan+UBSan debug build — pytest 149/151 (the 2 failures are the wall-clock thresholds in test_topology, expected for a debug+sanitizer build), 0 sanitizer errors; run_exercise 0 problems (25 OK + 16 clean Python exceptions)
Final: Ruling: finishing-a-development-branch not run — user commits after manual testing; no git operations without approval — cost if wrong: none.
B-32 (2026-11-30): symbol rule — trim leading spaces / trailing line endings only, other non-letters raise, messages quote input as typed; case folding kept (user choice); tests test_periodic.py; suite 164 passed.
B-26 (2026-11-30): getMassCenter full precision (floor to 6 decimals removed); tests test_molecule.py (2 new, test_translate to approx); suite passed.
B-38: Ruling: step-start markers extended to 'l1.exe' and ' Link1:' — Opt Freq internal steps start with '(Enter .../l1.exe)' + 'Link1: Proceeding to internal job step', not 'Initial command:' (found by test_thermo) — cost if wrong: a trailing footer containing 'l1.exe' would still count as a link (harmless, as before).
B-38: complete — 170 tests; 53/53 corpus logs load (48 cluster logs crashed before); outputs identical to old build (old with link=1 for footer logs; 7 test logs identical with default link).
B-28: Ruling: unused members (stdT, aLumoFinder, polarFinder, routeFinder2/3) kept declared in the header (still reset in the destructor) — only their per-line searches removed — cost if wrong: none.
B-28 (Option A): complete — searches per line 20 -> 13 + empty-line skip; 57-log outputs identical; corpus parse 0.189 -> 0.144 s (best of 5); test_g16_reader.py (7) passes on both builds; suite 177 passed.
Round 2 (2026-11-30): B-25 copy() full copy; B-34 no-atom mass centre raises + bondFixer/alignFrame messages '(N atoms)'; B-35 Vector3D/Point.setCoords/Quaternion require 3 coordinates (Ruling: Quaternion included, same flaw, C++ only — cost if wrong: none); suite 185.
B-36: safe __iter__ (MoleculeIterator by index, shared handles) + __getitem__ takes Python int (huge index -> IndexError); note: test_iterator_returns_itself written together with its fix (not watched failing first); suite 190.
B-33: getCoords('s')/toStr('s') rounded to 1e-10 (setCoord uses unrounded values); round-trip test tolerances 1e-12 -> 1e-9 as a direct consequence; suite 193.
B-24: RMSD = unweighted Kabsch, no side effects, no reflections; test_rmsd.py; matches numpy Kabsch to 2e-15 over 300 random cases. B-27: Molecule.getMolecule default symbol=False (test failed on previous build, passes now). Suite 200.
B-40a: alignMolecule — PCA on centred coordinates, charge points rotate (test_align.py). B-40b: standardOrientation() mass-based (z longest, y middle, x shortest; third-moment/first-atom signs; atom rule for equal moments); 7 molecule types x 50 random orientations identical to 1e-8; ASan/UBSan 0 errors (2 expected wall-clock failures under debug). Suite 223. Note: getRotationMatrix divides by 0 if the principal axis is exactly antiparallel to the target — not reproduced, recorded as backlog B-41.
B-29: explicit IndexError messages (function, index, valid range, 0- or 1-based) for getAtom, bondLength, valenceAngle, torsion, alignBond, moveTail, Matrix.elem/[i]/replace; test_messages.py; suite 235. Round 2 complete.
Bug 2 (B-44): getEnergy = highest-level total present (CCSD(T)/QCISD(T) > E(Corr) > MP4(SDTQ) > MP3 > MP2 > double hybrid > SCF), read by rfind over the link after the loop; RuntimeError if none. MP3 returned garbage and MP4 0.0 before (pattern never matched, value uninitialised). 9 g16 logs match archive totals to 1e-7; 57-log corpus identical; suite 246.
Bug 2: rfind replaced by forward-find lastIndexOf — rfind in libstdc++ compares at every position (parse 0.293 s); forward find uses memchr (0.165 s; 0.144 s before bug 2). Corpus identical.
Bug 3 (B-45): withExtension() — extension only from the file-name part; toGJF/toXYZ; %chk follows; suite 255.
Bug 6 (B-46): requireThermo() in ZPE/ZPVE/H/S/G (need thermoAsw and the block) and sigmaR/q* (need thermoAsw); suite 272; corpus identical.
Bug 1 (B-43): charge/multiplicity from the first line starting ' Charge =' (prefix compare until found), whole integers; tests test_g16_charge.py (+ anion, cation, counterpoise logs); suite 278; corpus identical; parse 0.165 -> 0.152 s.
Bug 4 (B-47): Atom == within 1e-10 A (same Z and mass), != bound correctly (was operator==), ordering/comp by atomic number then mass (was covalent radius); test_atom_compare.py; suite 284.
Bug 5 (B-48): Vector3D __truediv__ (ZeroDivisionError on 0), __rmul__, __neg__ (~ kept); test_vector_ops.py; suite 288.
