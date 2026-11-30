"""Time and peak memory of G16LOGfile on a list of logs. Usage: python g16_bench.py <list> <repeats>"""
import resource, sys, time
import MoleKing as mk
paths = open(sys.argv[1]).read().split()
reps = int(sys.argv[2])
best = float("inf")
for _ in range(reps):
    t0 = time.perf_counter()
    for p in paths:
        text_flags = {}
        try:
            mk.G16LOGfile(p)
        except Exception:
            pass
    best = min(best, time.perf_counter() - t0)
print(f"time {best:.4f} s  peak RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024:.1f} MB")
