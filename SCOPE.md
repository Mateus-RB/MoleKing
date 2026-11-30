# SCOPE

## Aim

MoleKing is a Python module written in C++ (pybind11, CMake, Eigen) for theoretical chemistry: Atom/Molecule/SupraMolecule objects, geometry tools, Gaussian/ORCA/Psi4 output readers, and XYZ/GJF/PovRay writers.

Work on branch `Revision` implements EFIELD_BACKLOG.md so that an "EField skill" can generate every Gaussian/ORCA input and read every output through MoleKing.

## Fixed decisions

- Work only on branch `Revision` (sandbox, not merged into main for a long time).
- MoleKing on other branches and the user's `lab` environment must keep working.
- Every git operation needs the user's explicit approval.
- Root build files (CMakeLists.txt etc.) may be edited on Revision.
- Test builds are installed only into micromamba env `mk-dev`, never `lab`.
- Tests are added with every change (tests/).
- The user must understand every line; small steps.

## Project-specific rules

- Build note: the repo `build/` directory holds a stale CMake cache from the old path /mnt/Data/MoleKing, so `pip install .` inside the repo fails. Build from a copy of the tree.
