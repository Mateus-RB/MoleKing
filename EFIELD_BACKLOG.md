# MoleKing backlog for the EField skill

Written 2026-11-26 from a read of `main` (0ece191). Branch for this work: `Revision`.
The EField skill will generate every Gaussian/ORCA input and read every output through MoleKing.
Items marked **(verify)** need a check against the program manual before coding.

## 1. Alignment (needed by all field protocols)

1. **Three-atom frame.** Add e.g. `alignFrame(a, b, c, axis='z', plane='xz')`: atom a at the origin,
   a→b along +axis, atom c in the chosen plane on its positive side. Deterministic, documented, returns
   (or stores) the rotation matrix applied. Today `alignBond(a, b)` leaves the rotation about the axis
   free, and the `toGJF(zmatrix=True, bondFixer=[a,b])` frame depends implicitly on the third atom of
   the reordered Z-matrix.
2. **Vector transform helpers.** Rotate a field vector between the input frame and the molecular frame,
   so a field can be specified in the molecular frame and written in the input frame (or the reverse).

## 2. `Molecule.toGJF`

3. **Bug:** `else if (bondFixer.size() == 1 || bondFixer.size() > 2)` is unreachable (the first branch
   catches any non-empty list), so invalid `bondFixer` sizes never raise.
4. **Field with Cartesian coordinates.** The warning "Geometry Optimization with Electric field can only
   be applied to zmatrix" forces Z-matrix inputs (also for TS searches). Allow Cartesian + `NoSymm`
   optimisations with `Field=Read` **(verify** that Gaussian keeps the input orientation**)**.
5. **`NoSymm` added automatically** whenever `EField` is set (check current behaviour).
6. **Field precision.** `to_string` writes 6 decimals; allow a format (e.g. `%.8e`) for small fields.
7. **Frozen atoms.** Option to freeze by index list or by element (`opt=ReadOpt` with
   `noatoms atoms=... notatoms=...`, or `-1` flags), and return the frozen list so it can be logged and
   checked.
8. **Per-element basis/ECP** (`Gen`/`GenECP` blocks, e.g. 6-311+G(d,p) on light atoms + SDD on Au).
9. **Multi-step jobs.** `--Link1--` steps (opt+freq → single point, `field=checkpoint`,
   `geom=check guess=read`, `%oldchk`).
10. **Keywords as arguments:** `Temperature=`, `Stable=Opt`, `Opt=(TS,CalcFC,NoEigenTest)`.

> **Deferred (2026-11-26):** items 7–10 are postponed. They will go into a future `G16InputFile`
> class (built step by step: route, frozen atoms, Gen/GenECP, `--Link1--` steps, options) instead of
> more `toGJF` arguments; `toGJF` stays as it is.

## 3. ORCA

11. **Merge the ORCA parser** (`origin/ORCAlogfile`) into `main`; `main` has no ORCA reader.
12. **`toORCA()` input writer:** method/basis, `%pal`, `%maxcore`, charge/multiplicity, Cartesian
    coordinates, per-element basis/ECP, frozen atoms (`%geom Constraints {C n C} end`), TS optimisation
    (`OptTS`, initial Hessian), `Freq`, stability analysis, point charges (external file), and the field
    (`%scf EField x, y, z end`) **(verify** syntax, units, sign convention, and whether gradients with
    a field are supported for optimisation in the installed ORCA version**)**.
> **Deferred (2026-11-26):** item 12 is postponed to a future `OrcaInputFile` class, the ORCA
> counterpart of `G16InputFile`.

13. **ORCA parser fields:** termination, final energy, dipole vector, frequencies (imaginary count),
    thermochemistry, atomic charges, printed field, final geometry, stability result.

## 4. `G16LOGfile` (fields the skill's checker needs)

14. Termination status per link (Normal / Error, error message).
15. Imaginary-frequency count (helper over `getVibFrequencies`).
16. Route section per link; printed field values (to compare with the planned field).
17. Choice of orientation in `getMolecule` (input vs standard).
18. Dipole vector per link, with its orientation stated.
19. Atomic charges (Mulliken, Hirshfeld) per atom, for group charges.
20. Wavefunction stability result.

> **Plan approved, on hold (2026-11-26).** Not started; the user has points to work out first.
> All methods act on the link chosen with `link=` (default: last).
> - 14: `getTermination()` → `"normal"` / `"error"` / `"incomplete"`; `getErrorMessage()`.
>   **Decision:** the constructor reads error-terminated and incomplete logs instead of throwing;
>   getters raise only when their own data is missing.
> - 15: `getImaginaryCount()` from the `Frequencies --` lines. **Decision:** requires
>   `thermoAsw=True` (raises otherwise), like `getVibFrequencies()`.
> - 16: `getRoute()` (full route, wrapped lines joined); `getField()` → [x, y, z] au from
>   "An electric field of" — Gaussian prints only 4 decimals there, and nowhere else in the log.
> - 17: `getMolecule(orientation="auto")`; `"auto"` = current behaviour (standard if present, else
>   input); `"input"` / `"standard"` raise if absent.
> - 18: `getDipoleVector()` → [x, y, z, tot] Debye; `getDipoleOrientation()` → `"standard"` /
>   `"input"` (confirm with a g16 run which orientation the dipole block uses).
> - 19: `getCharges(kind="mulliken" | "hirshfeld" | "cm5")`, one value per atom.
> - 20: `getStability()` → Gaussian's sentence, `""` if no stability analysis.
> - Fix: charge/multiplicity read as whole fields (today one character at a fixed offset, so
>   charge −1 is read as +1).
> - Test logs from local g16 HF/STO-3G runs: water + field + NoSymm + Pop=Hirshfeld with a
>   `Stable` Link1 step; OH⁻ (charge −1); planar NH₃ Freq (1 imaginary); water
>   Opt(MaxCycles=1) ending in error termination. Tests in `tests/test_g16_fields.py`.

## 5. Tests

21. Tests for the three-atom frame, field writing (Gaussian and ORCA), frozen-atom writing, and the new
    parser fields, using small molecules.

## 6. Repository note

22. `.git/sequencer` holds an unfinished multi-commit `git revert` (head 73bbd43; commits f3627d1 …
    0ed1746 on pyproject.toml/setup.py). `git status` reports "Revert currently in progress" and refuses
    to switch branches. Resolve with `git revert --quit` (keeps the current HEAD) or `git revert --abort`.
    The `Revision` branch was created with `git branch` (no checkout) for this reason.

## 7. From the performance audit (2026-11-26, report: `perf_audit/CHANGES_PERFORMANCE.md`)

Open issues (found, not changed):

23. `SupraMolecule` iteration (`for mol in supra`) returns references into its `vector<Molecule>`;
    they go stale after `addMolecule`/`removeMolecule` (same problem `Molecule` had for atoms).
24. `RMSD` moves the calling molecule's mass centre (side effect) and does no rotational fit.
25. `Molecule.copy()` does not copy charge and multiplicity.
26. `getMassCenter` truncates to 6 decimals (`floor(x*1e6)/1e6`).
27. Python bindings without the C++ default arguments: `Molecule.getMolecule`,
    `SupraMolecule.moveMassCenter`, `SupraMolecule.moveTail`.
28. G16 reader: about 20 substring searches per log line (~30 % of a parse after the audit).
29. Errors from `.at()` read `vector::_M_range_check: ...` (correct `IndexError`, technical text).

Deferred minor review findings:

30. Bond decision can differ from the original code for a pair placed exactly at the cut-off
    (`VDW*ri + VDW*rj` vs `VDW*(ri+rj)` rounding).
31. `Molecule` has no move constructor/assignment: by-value returns and `SupraMolecule` reallocation
    deep-copy atoms (atoms taken while iterating a `SupraMolecule` detach after `addMolecule`).
32. `PeriodicTable::normalizeSymbol` passes `char` to `toupper`/`tolower`; cast to `unsigned char`
    (undefined for non-ASCII input; MSVC debug asserts).
33. `Point` given in spherical coordinates returns them up to rounding (θ = 29.999999999999993);
    changing θ of a point on the z axis uses φ = 0.
34. `toGJF` `bondFixer` error on an empty molecule prints `size()-1` underflow (18446744073709551615);
    `getMassCenter` is NaN for a molecule with only charge points (pre-existing).
35. `Point.setCoords([1.0])` and `Vector3D([1.0], ...)` read past the end of the short list (pre-existing).
36. Without `__iter__`, `isinstance(mol, collections.abc.Iterable)` is False and `mol[2**40]` raises
    `TypeError` instead of `IndexError`.

## 8. Program-specific atom labels (added 2026-11-30)

37. **Each program's input/output classes own that program's atom-label conventions**, instead of a
    general rule in `Atom`/`PeriodicTable`. Known cases:
    - Psi4: prints symbols in capitals (`BR`, `CL`); ghost atoms as `Gh(HE)` (input `@He`, `Gh(H)`).
    - ORCA: point charges `Q` (input `Q 0.5 x y z`), dummy atoms `DA` printed as `XX`, ghosts `H :`
      printed as plain `H`.
    - G16/G09: ghost atoms `Bq` / `H-Bq` (listed with their real Z, atom type 1000), dummy atoms `X`
      (left out of the orientation tables), fragment labels `O(Fragment=1)`, Z = 0 maps to table key `00`.
    Today: `Atom` normalises letter case for everybody and the ORCA/Psi4 readers turn non-element labels
    into placeholder atoms (Z = 0, mass 0, label kept). Goal: move these conventions into the readers and
    the future writers (`G16InputFile`, `OrcaInputFile`, a Psi4 writer), so `Atom` can stay strict.

## 9. G16 reader (added 2026-11-30)

38. **Done 2026-11-30.** Segmentation fault on logs with text after the last "Normal termination"
    (cluster job-script timings) or without a geometry / orbital block. Fixed in `detectLink` (a trailing
    piece is a link only if it contains `Initial command:`, `l1.exe` or `Link1:`) and with clear
    `RuntimeError`s for missing blocks.
39. **Targeted reader (Option C of B-28).** Replace the line-by-line pattern loop with per-quantity
    searches on the link text: `rfind` for last-occurrence values (SCF energy, final geometry, dipole,
    last orbitals, termination), `find` for first-occurrence values (route, basis, charge/multiplicity),
    a forward scan only for all-occurrence values (excited states, frequencies, NLO tables). Stores one
    geometry instead of all. Design together with B-14…20; validate on the 55-log corpus.
    Note (measured 2026-11-30): find the last occurrence with forward `find()` calls, not `rfind()` —
    libstdc++ `rfind` compares at every position and doubled the parse time in a test.

## 10. Performance round 2 follow-ups (added 2026-11-30)

40. **Done 2026-11-30.** `alignMolecule(axis)` fixed (centred PCA, charge points rotate) and
    `standardOrientation()` restored as a mass-based, reference-free orientation (z longest extent,
    y middle, x shortest; third-moment / first-atom sign rules; lowest-numbered atoms fix symmetric molecules).
41. `Molecule::getRotationMatrix` (used by `alignMolecule`) divides 0/0 when the principal axis is exactly
    antiparallel to the target axis. Not reproduced in tests (the eigen-solver returned the other sign);
    a robust form is `Eigen::Quaterniond::FromTwoVectors`.

## 11. G16 reader follow-ups (added 2026-11-30)

39. **Done 2026-11-30.** Targeted reader (see `perf_audit/CHANGES_PERFORMANCE.md` §11).
49. `getVibFrequencies` with `Freq=HPModes` returns every frequency twice (high-precision table
    `Frequencies ---` and the normal table); `get_qVib` is then wrong. Read only one table.
50. Point-charge sub-parser (`setChargePoints`, `cpAsw`): 750 000 charges take ~1.5 s and most of the
    memory on a 64 MB ASEC log; parse with `strtod` and reserve the vector instead of `istringstream`
    per line.
