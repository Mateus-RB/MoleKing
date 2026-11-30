"""RSS after k repeated G16LOGfile(MK_polar.log) parses: a real leak grows linearly with k."""
import gc, os, sys
import MoleKing as mk
import bench
path = os.path.join(bench.TESTS, "MK_polar.log")
for _ in range(20):
    mk.G16LOGfile(path, polarAsw=True)
gc.collect(); start = bench.rss_kb()
done = 0
for k in (250, 500, 1000, 2000):
    while done < k:
        mk.G16LOGfile(path, polarAsw=True); done += 1
    gc.collect()
    print(f"after {k:5d} parses: RSS +{bench.rss_kb() - start:6d} kB", flush=True)
