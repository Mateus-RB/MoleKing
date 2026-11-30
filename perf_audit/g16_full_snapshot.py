"""Record every G16LOGfile result in detail (old-vs-new comparison for the targeted reader, B-39).

Usage: python g16_full_snapshot.py <list of logs> <out.json>
Each log is opened with the options its content calls for (polarAsw, thermoAsw, tdAsw, cpAsw) and once per link.
"""
import json, sys
import MoleKing as mk

def safe(f):
    try:
        v = f()
        if isinstance(v, mk.Molecule):
            return [str(v), v.getCharge(), v.getMultiplicity(), v.getChargePoints()] + \
                   [[a.getAtomicSymbol(), a.getX(), a.getY(), a.getZ()] for a in v]
        if isinstance(v, dict):
            return {str(k): v[k] for k in sorted(v, key=str)}
        return v
    except Exception as e:
        return f"EXC {type(e).__name__}: {e}"

out = {}
for path in open(sys.argv[1]).read().split():
    text = open(path, errors="replace").read()
    flags = dict(polarAsw="Electric dipole moment (input orientation)" in text, thermoAsw="Frequencies --" in text,
                 tdAsw="Excited State " in text, cpAsw="Point Charges:" in text)
    n = safe(lambda: int(mk.G16LOGfile(path).getLinkSize()))
    links = range(1, n + 1) if isinstance(n, int) else [-1]
    for link in links:
        f = safe(lambda: mk.G16LOGfile(path, link=link, **flags))
        key = f"{path}#{link}"
        if isinstance(f, str):
            out[key] = {"ctor": f}; continue
        r = {g: safe(getattr(f, g)) for g in ["getEnergy", "getMolecule", "getOrbitals", "getMethod", "getBasis",
                                              "getDate", "getLinkSize", "__str__"]}
        r.update({f"getDipole({a})": safe(lambda: f.getDipole(a)) for a in ["tot", "x", "y", "z"]})
        r.update({f"getHOMO({i})": safe(lambda: f.getHOMO(i)) for i in [0, -1, -2]})
        r.update({f"getLUMO({i})": safe(lambda: f.getLUMO(i)) for i in [0, 1]})
        if flags["tdAsw"]:
            r["getTransitions"] = safe(f.getTransitions)
        if flags["thermoAsw"]:
            for g in ["getVibFrequencies", "getZPE", "getZPVE", "getH", "getS", "getG", "get_sigmaR", "get_qEle",
                      "get_qVib", "get_qRot", "get_qTrans", "get_qTot"]:
                r[g] = safe(getattr(f, g))
        if flags["polarAsw"]:
            freqs = safe(f.getNLOFrequency)
            r["getNLOFrequency"] = freqs
            r["getNLO(input)"] = safe(lambda: f.getNLO("input"))
            r["getNLO(dipole)"] = safe(lambda: f.getNLO("dipole"))
            for w in (freqs if isinstance(freqs, list) else []):
                for o in ["input", "dipole"]:
                    for u in ["au", "esu", "SI"]:
                        r[f"alpha({w},{o},{u})"] = safe(lambda: f.getAlpha(o, u, w))
                        for s in [0, 1]:
                            r[f"beta({w},{o},{u},{s})"] = safe(lambda: f.getBeta(o, u, w, s))
                            r[f"gamma({w},{o},{u},{s})"] = safe(lambda: f.getGamma(o, u, w, s))
        r["flags"] = flags
        out[key] = r
json.dump(out, open(sys.argv[2], "w"), indent=0, default=str, sort_keys=True)
print(f"{len(out)} links recorded")
