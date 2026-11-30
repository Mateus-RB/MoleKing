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
