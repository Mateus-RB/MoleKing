"""Survey of the patterns G16LOGfile reads: occurrences per link and whether their values differ.

Usage: python g16_pattern_survey.py <list of log paths>
For each pattern: links where it appears, max occurrences in one link, and in how many links with >1
occurrence the values differ (then first vs last matters).
"""
import re, sys, collections

PATTERNS = {   # name: (substring that identifies the line, how many following lines form the value)
    "route ' #'":                 (" #", 0),
    "SCF Done":                   ("SCF Done:", 0),
    "Convergence not met":        ("Convergence criterion not met", 0),
    "Charge = (line start)":      ("^ Charge =", 0),
    "Standard basis":             ("Standard basis:", 0),
    "Normal termination":         (" Normal termination of Gaussian", 0),
    "Dipole ' Tot='":             (" Tot=", 0),
    "Input orientation block":    ("Input orientation:", 30),
    "Standard orientation block": ("Standard orientation:", 30),
    "Alpha occ. eigenvalues (block start)": ("BLOCK: Alpha  occ. eigenvalues --", 0),
    "Beta occ. eigenvalues (block start)":  ("BLOCK: Beta  occ. eigenvalues --", 0),
    "Point Charges":              ("Point Charges:", 0),
    "Excited State lines":        ("Excited State ", 0),
    "Frequencies lines":          (" Frequencies --", 0),
    "Principal axes (inertia)":   ("Principal axes and moments of inertia in atomic units:", 3),
    "ZPE (sum el.+ZPE)":          ("Sum of electronic and zero-point Energies=", 0),
    "ZPVE":                       (" Zero-point vibrational energy", 1),
    "Rotational symmetry number": ("Rotational symmetry number", 0),
    "Enthalpy":                   ("Sum of electronic and thermal Enthalpies=", 0),
    "Entropy table":              ("E (Thermal)             CV                S", 2),
    "Free energy":                ("Sum of electronic and thermal Free Energies=", 0),
    "q electronic":               (" Electronic      0", 0),
    "NLO dipole (input orient.)": ("Electric dipole moment (input orientation):", 0),
    "NLO dipole (dipole orient.)": (" Electric dipole moment (dipole orientation):", 0),
}

def links(text):
    parts, cur = [], []
    for line in text.splitlines():
        cur.append(line)
        if " Normal termination" in line:
            parts.append(cur); cur = []
    if cur and any(("Initial command:" in l or "l1.exe" in l or " Link1:" in l) for l in cur):
        parts.append(cur)
    return parts

stats = collections.defaultdict(lambda: {"links": 0, "max": 0, "multi": 0, "differ": 0, "examples": set()})
for path in open(sys.argv[1]).read().split():
    for link in links(open(path, errors="replace").read()):
        for name, (key, extra) in PATTERNS.items():
            vals = []
            for i, line in enumerate(link):
                if key.startswith("^"):
                    hit = line.startswith(key[1:])
                elif key.startswith("BLOCK: "):
                    k = key[7:]; hit = k in line and (i == 0 or k not in link[i - 1])
                else:
                    hit = key in line
                if name == "Dipole ' Tot='" and ("Dipole=" in line or "NTot=" in line):
                    hit = False
                if name == "Excited State lines" and ("Excited State =" in line or "symmetry could not" in line):
                    hit = False
                if hit:
                    vals.append("\n".join(link[i:i + 1 + extra]))
            if not vals:
                continue
            s = stats[name]; s["links"] += 1; s["max"] = max(s["max"], len(vals))
            if len(vals) > 1:
                s["multi"] += 1
                if len(set(vals)) > 1:
                    s["differ"] += 1
                    s["examples"].add(path.split("/")[-1])

print(f"{'pattern':40s} {'links':>5s} {'max/link':>8s} {'links>1':>7s} {'differ':>6s}  example logs where values differ")
for name in PATTERNS:
    s = stats[name]
    print(f"{name:40s} {s['links']:5d} {s['max']:8d} {s['multi']:7d} {s['differ']:6d}  {', '.join(sorted(s['examples'])[:3])}")
