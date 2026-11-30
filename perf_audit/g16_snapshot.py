"""Record every G16LOGfile output for a list of logs (old-vs-new reader comparison).

Usage: python g16_snapshot.py <list of log paths> <out.json>
Options are switched on when the log contains the matching section (polar, thermo, TD).
"""
import json, os, sys, time
import MoleKing as mk

def safe(f):
    try:
        v = f()
        if isinstance(v, mk.Molecule):
            return [str(v)] + [[a.getAtomicSymbol(), a.getX(), a.getY(), a.getZ()] for a in v]
        return v
    except Exception as e:
        return f"EXC {type(e).__name__}: {e}"

out, total = {}, 0.0
for path in open(sys.argv[1]).read().split():
    text = open(path, errors="replace").read()
    flags = dict(polarAsw="Electric dipole moment (input orientation)" in text,
                 thermoAsw="Frequencies --" in text,
                 tdAsw="Excited State " in text)
    t0 = time.perf_counter()
    link = int(os.environ.get("MK_LINK", "-1"))  # MK_LINK=1 reads the first link (old build on footer logs)
    f = safe(lambda: mk.G16LOGfile(path, link=link, **flags))
    total += time.perf_counter() - t0
    if isinstance(f, str):
        out[path] = {"ctor": f}; continue
    rec = {n: safe(getattr(f, n)) for n in ["getEnergy", "getMolecule", "getDipole", "getHOMO", "getLUMO",
           "getOrbitals", "getMethod", "getBasis", "getDate", "getLinkSize", "__str__"]}
    if flags["thermoAsw"]:
        rec.update({n: safe(getattr(f, n)) for n in ["getVibFrequencies", "getZPE", "getH", "getS", "getG"]})
    if flags["tdAsw"]:
        rec["getTransitions"] = safe(f.getTransitions)
    if flags["polarAsw"]:
        rec["getNLOFrequency"] = safe(f.getNLOFrequency)
        rec["getAlpha"] = safe(lambda: f.getAlpha(frequency=f.getNLOFrequency()[0]))
        rec["getBeta"] = safe(lambda: f.getBeta(frequency=f.getNLOFrequency()[0]))
    rec["flags"] = flags
    out[path] = rec
json.dump(out, open(sys.argv[2], "w"), indent=0, default=str)
print(f"{len(out)} logs, parse time {total:.3f} s")
