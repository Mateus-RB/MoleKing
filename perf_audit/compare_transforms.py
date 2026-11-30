"""Apply the same transforms with a given MoleKing build and dump coordinates (for old-vs-new comparison)."""
import json, sys
import MoleKing as mk
sys.path.insert(0, __import__("os").path.dirname(__file__))
import bench

out = {}
m = bench.alkane(62)
m.spinMolecule(37.0, "x"); m.spinMolecule(-12.5, mk.Vector3D([0.3, 0.4, 0.5]).normalize())
out["spin"] = [a.getPos() for a in m]
m.translation(mk.Vector3D([1.2, -3.4, 5.6])); out["translation"] = [a.getPos() for a in m]
m.moveMassCenter(0.5, 0.5, 0.5); out["moveMassCenter"] = [a.getPos() for a in m]
m.alignBond(3, 7, "z"); out["alignBond"] = [a.getPos() for a in m]
m.alignMolecule("y"); out["alignMolecule"] = [a.getPos() for a in m]
a = mk.Atom("C", 1.0, 2.0, 3.0); a.rotationAxis(33.0, mk.Vector3D([0, 0, 1])); out["atomRotation"] = [a.getPos()]
p = mk.Point(1.0, 2.0, 3.0); out["pointSpherical"] = [p.getCoords("s")]
json.dump(out, open(sys.argv[1], "w"))
