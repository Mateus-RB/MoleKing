"""MoleKing performance / memory harness.

Usage:
    python bench.py time  out.json     # timings vs system size
    python bench.py leak  out.json     # memory growth per call (RSS)

Which MoleKing is used is decided by PYTHONPATH (e.g. point it at perf_audit/baseline_so
to measure the original build). Only the standard library is used.
"""
import gc
import json
import math
import os
import sys
import tempfile
import time

import MoleKing as mk

HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.join(os.path.dirname(HERE), "tests")
TMP = tempfile.mkdtemp(prefix="mkbench_")


# ---------------------------------------------------------------- molecules
def water_box(n_atoms):
    """Grid of water molecules, 3.1 A apart; about n_atoms atoms."""
    n_mol = max(1, n_atoms // 3)
    side = math.ceil(n_mol ** (1 / 3))
    mol = mk.Molecule()
    k = 0
    for i in range(side):
        for j in range(side):
            for l in range(side):
                if k == n_mol:
                    return mol
                x, y, z = 3.1 * i, 3.1 * j, 3.1 * l
                mol.addAtom("O", x, y, z)
                mol.addAtom("H", x + 0.96, y, z)
                mol.addAtom("H", x - 0.24, y + 0.93, z)
                k += 1
    return mol


def alkane(n_atoms):
    """Zig-zag linear alkane C_nH_(2n+2) with about n_atoms atoms (has dihedrals)."""
    n_c = max(2, (n_atoms - 2) // 3)
    mol = mk.Molecule()
    for i in range(n_c):
        s = 1 if i % 2 == 0 else -1
        cx, cy = 1.25 * i, 0.45 * s
        mol.addAtom("C", cx, cy, 0.0)
        mol.addAtom("H", cx, cy + 0.63 * s, 0.89)
        mol.addAtom("H", cx, cy + 0.63 * s, -0.89)
    mol.addAtom("H", -1.09, 0.45, 0.0)
    last = n_c - 1
    mol.addAtom("H", 1.25 * last + 1.09, 0.45 * (1 if last % 2 == 0 else -1), 0.0)
    return mol


def coords(n_atoms):
    mol = water_box(n_atoms)
    return [(a.getAtomicSymbol(), a.getX(), a.getY(), a.getZ()) for a in mol]


# ---------------------------------------------------------------- operations
# Each entry: name -> (setup(n) -> state, op(state)). setup is not timed.
def _build(n):
    return coords(n)


def op_build(c):
    m = mk.Molecule()
    for s, x, y, z in c:
        m.addAtom(s, x, y, z)


OPS = {
    "Molecule.addAtom (build)": (_build, op_build),
    "Atom(symbol) x N": (_build, lambda c: [mk.Atom(s, x, y, z) for s, x, y, z in c]),
    "iterate + getX/Y/Z": (water_box, lambda m: [(a.getX(), a.getY(), a.getZ()) for a in m]),
    "__getitem__ x N": (water_box, lambda m: [m[i].getX() for i in range(len(m))]),
    "getMassCenter": (water_box, lambda m: m.getMassCenter()),
    "moveMassCenter": (water_box, lambda m: m.moveMassCenter(1.0, 2.0, 3.0)),
    "translation": (water_box, lambda m: m.translation(mk.Vector3D([1.0, 0.5, 0.2]))),
    "spinMolecule(axis)": (water_box, lambda m: m.spinMolecule(30.0, "z")),
    "alignMolecule": (water_box, lambda m: m.alignMolecule("x")),
    "alignBond": (water_box, lambda m: m.alignBond(0, 1, "z")),
    "alignFrame": (water_box, lambda m: m.alignFrame(0, 1, 2)),
    "getMM": (water_box, lambda m: m.getMM()),
    "getMolecule (strings)": (water_box, lambda m: m.getMolecule(False)),
    "__str__": (water_box, lambda m: str(m)),
    "copy": (water_box, lambda m: m.copy()),
    "== (self)": (water_box, lambda m: m == m),
    "RMSD(self copy)": (water_box, lambda m: m.RMSD(m.copy())),
    "getIRCBonds (water box)": (water_box, lambda m: (m.setVDWRatio(1.3), m.getIRCBonds())),
    "getIRCDihedrals (alkane)": (alkane, lambda m: (m.setVDWRatio(1.3), m.getIRCDihedrals())),
    "bondLength x N": (water_box, lambda m: [m.bondLength(0, i) for i in range(1, len(m))]),
    "toXYZ": (water_box, lambda m: m.toXYZ(os.path.join(TMP, "b.xyz"))),
    "toGJF cartesian": (water_box, lambda m: m.toGJF(os.path.join(TMP, "b.gjf"))),
    "toGJF zmatrix (alkane)": (alkane, lambda m: m.toGJF(os.path.join(TMP, "z.gjf"), zmatrix=True)),
    "removeElement('H')": (water_box, lambda m: m.copy().removeElement("H")),
    "PovRay": (water_box, lambda m: mk.PovRay(m)),
}

SIZES = [30, 300, 3000]
LIMIT_S = 60.0  # skip a size if the extrapolated time exceeds this


def time_op(setup, op, n, reps):
    best = float("inf")
    for _ in range(reps):
        state = setup(n)
        gc.collect()
        t0 = time.perf_counter()
        op(state)
        best = min(best, time.perf_counter() - t0)
    return best


def run_time(out):
    results = {}
    cwd = os.getcwd()
    os.chdir(TMP)  # PovRay writes into the working directory
    for name, (setup, op) in OPS.items():
        results[name] = {}
        last = None
        for n in SIZES:
            if last is not None and last * (n / prev_n) ** 2 > LIMIT_S:
                results[name][n] = None
                print(f"{name:32s} N={n:5d}  skipped (would take > {LIMIT_S:.0f} s)", flush=True)
                continue
            reps = 5 if n <= 300 else 2
            t = time_op(setup, op, n, reps)
            results[name][n] = t
            last, prev_n = t, n
            print(f"{name:32s} N={n:5d}  {t * 1e3:12.3f} ms", flush=True)
    # parsers
    for log in ["MK_test1.log", "MK_link.log", "MK_polar.log", "MK_Thermo.log", "MK_orbitals.log"]:
        path = os.path.join(TESTS, log)
        flags = dict(polarAsw=True) if "polar" in log else dict(thermoAsw=True) if "Thermo" in log else {}
        t = min(_timeit(lambda: mk.G16LOGfile(path, **flags)) for _ in range(5))
        results[f"G16LOGfile {log}"] = {"file": t}
        print(f"G16LOGfile {log:22s} {t * 1e3:12.3f} ms", flush=True)
    path = os.path.join(TESTS, "MK_Test.out")
    t = min(_timeit(lambda: mk.Psi4OUTfile(path)) for _ in range(5))
    results["Psi4OUTfile MK_Test.out"] = {"file": t}
    print(f"Psi4OUTfile MK_Test.out            {t * 1e3:12.3f} ms", flush=True)
    os.chdir(cwd)
    json.dump(results, open(out, "w"), indent=1)


def _timeit(f):
    t0 = time.perf_counter()
    f()
    return time.perf_counter() - t0


# ---------------------------------------------------------------- leaks
def rss_kb():
    with open("/proc/self/statm") as f:
        return int(f.read().split()[1]) * os.sysconf("SC_PAGE_SIZE") // 1024


def run_leak(out):
    """Repeat each op many times on a fresh small system; report RSS growth per call."""
    results = {}
    cwd = os.getcwd()
    os.chdir(TMP)
    n, warm, reps = 30, 30, 1000
    for name, (setup, op) in OPS.items():
        for _ in range(warm):
            op(setup(n))
        gc.collect()
        before = rss_kb()
        for _ in range(reps):
            op(setup(n))
        gc.collect()
        grow = (rss_kb() - before) / reps
        results[name] = grow
        print(f"{name:32s} {grow * 1024:10.1f} bytes/call", flush=True)
    for log in ["MK_test1.log", "MK_polar.log", "MK_Thermo.log"]:
        path = os.path.join(TESTS, log)
        flags = dict(polarAsw=True) if "polar" in log else dict(thermoAsw=True) if "Thermo" in log else {}
        for _ in range(20):
            mk.G16LOGfile(path, **flags)
        gc.collect()
        before = rss_kb()
        for _ in range(300):
            mk.G16LOGfile(path, **flags)
        gc.collect()
        grow = (rss_kb() - before) / 300
        results[f"G16LOGfile {log}"] = grow
        print(f"G16LOGfile {log:22s} {grow * 1024:10.1f} bytes/call", flush=True)
    os.chdir(cwd)
    json.dump(results, open(out, "w"), indent=1)


if __name__ == "__main__":
    mode, out = sys.argv[1], sys.argv[2]
    print("MoleKing from:", mk.__file__)
    {"time": run_time, "leak": run_leak}[mode](out)
