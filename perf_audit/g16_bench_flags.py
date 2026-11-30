"""Like g16_bench.py, but each log opened with the options its content calls for (all readers exercised)."""
import resource, sys, time
import MoleKing as mk
paths = open(sys.argv[1]).read().split()
flags = {}
for p in paths:
    t = open(p, errors="replace").read()
    flags[p] = dict(polarAsw="Electric dipole moment (input orientation)" in t, thermoAsw="Frequencies --" in t,
                    tdAsw="Excited State " in t, cpAsw="Point Charges:" in t)
best = float("inf")
for _ in range(int(sys.argv[2])):
    t0 = time.perf_counter()
    for p in paths:
        try:
            mk.G16LOGfile(p, **flags[p])
        except Exception:
            pass
    best = min(best, time.perf_counter() - t0)
print(f"time {best:.4f} s  peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.1f} MB")
