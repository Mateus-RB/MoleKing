"""Call every public MoleKing function, including edge cases, each in its own process.

Run under AddressSanitizer/UBSan (see run_exercise.sh) to detect out-of-bounds reads,
use-after-free, undefined behaviour and leaks. Each case prints OK, a Python exception
(acceptable: the error reached Python), or the process dies / ASan reports an error.

Usage: python exercise.py            -> runs all cases (spawns subprocesses)
       python exercise.py <name>     -> runs one case in this process
"""
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TESTS = os.path.join(os.path.dirname(HERE), "tests")

SETUP = r"""
import os, tempfile
import MoleKing as mk
TESTS = %r
os.chdir(tempfile.mkdtemp(prefix="mkex_"))
def water():
    m = mk.Molecule()
    m.addAtom("O", 0.0, 0.0, 0.0); m.addAtom("H", 0.96, 0.0, 0.0); m.addAtom("H", -0.24, 0.93, 0.0)
    return m
""" % TESTS

CASES = {
    # --- normal use of every public function -----------------------------------
    "PeriodicTable": "pt=mk.PeriodicTable(); pt.getAtomicNumber('C'); pt.getAtomicMass('C'); pt.getSymbol(6); pt.getCovalentRadii('C'); pt.getColor('C'); pt.getConstant('h'); pt.getConversion('amu_to_kg')",
    "Atom": "a=mk.Atom('C',1,2,3); b=mk.Atom(6,1,2,3); a==b; a!=b; a<b; a>b; a<=b; a>=b; str(a); a.setX(2); a.setNewPos(1,1,1); a.translation(mk.Vector3D([1,0,0])); a.rotationAxis(90, mk.Vector3D([0,0,1])); a.getPos(); a.setAtomicCharge(0.1); a.getAtomicRadio(); a.getAtomicMass()",
    "ChargePoint": "c=mk.ChargePoint(1,2,3,0.5); d=mk.ChargePoint(1,2,3,0.5); c==d; c!=d; str(c); c.translation(mk.Vector3D([1,0,0])); c.rotationAxis(90, mk.Vector3D([0,0,1])); c.setCharge(1)",
    "Molecule all": """m=water(); m.addChargePoints(1,1,1,0.1); m.addChargePoints(mk.ChargePoint(2,2,2,-0.1))
m.getAtom(1); m[0]; str(m); m.setCharge(1); m.setMultiplicity(2); m.setVDWRatio(1.3); len(m); [a for a in m]
m.copy(); m.normChargePoints(2); m.getMolecule(False); m.getChargePoints(); m.getMassCenter()
m.spinMolecule(30,'x'); m.spinMolecule(30, mk.Vector3D([1,1,0])); m.translation(mk.Vector3D([1,0,0]))
m.moveMassCenter(); m.moveTail(1); m.bondLength(0,1); m.valenceAngle(1,0,2); m.getIRCBonds(); m.getIRCAngles(); m.getIRCDihedrals()
m.toXYZ('a.xyz'); m.toGJF('a.gjf'); m.toGJF('b.gjf', zmatrix=True); m.alignMolecule('y'); m.alignBond(0,1,'z'); m.alignFrame(0,1,2)
m.RMSD(water()); m.getMM(); m==water(); m!=water(); m<water(); m>water(); m.removeAtom(2); m.removeAtom(m[0]); m.removeElement('H'); m.clear()""",
    "torsion": "m=mk.Molecule(); [m.addAtom(s,*p) for s,p in [('C',(0,0,0)),('C',(1.5,0,0)),('C',(2,1.4,0)),('C',(3.5,1.4,0.5))]]; m.torsion(0,1,2,3)",
    "SupraMolecule all": """s=mk.SupraMolecule(); s.addMolecule(water()); s.addMolecule(water()); s.addAtomToMolecule(0, mk.Atom('H',3,3,3)); s.addAtomToMolecule(1,'H',4,4,4)
str(s); s.getMolecule(0); s.setMultiplicity(1); s.getMultiplicity(); s.getCharge(); s.getSize(); s.getMassCenter(); s.translation(mk.Vector3D([1,0,0]))
s.moveMassCenter(0.0,0.0,0.0); s.moveTail(0,0,0.0,0.0,0.0); s.spinSupraMolecule(30,'z'); s.spinSupraMolecule(30, mk.Vector3D([0,1,0])); s.getIRCBonds(); s.getIRCAngles(); s.getIRCDihedrals()
[x for x in s]; s==s; s!=s; s<s; s>s; s.getSupraMM(); s.removeAtom(0,0); s.removeElement(1,'H'); s.removeElement('O'); s.removeMolecule(0)""",
    "Point/Spherical/Vector/Matrix": """p=mk.Point(1,2,3); p.getCoords('c'); p.getCoords('s'); p.setCoord('x',2); p.setCoords([1,1,1]); p.translation(mk.Vector3D([1,0,0])); p.rotation3D(30, mk.Vector3D([0,0,1])); str(p); p==p
mk.SphericalCoords(1,2,3).toSpherical(); mk.SphericalCoords(1,0.5,0.5,'s').toCartesian()
v=mk.Vector3D([1,2,3]); w=mk.Vector3D([0,1,0]); abs(v); v.normalize(); ~v; v*2; v+w; v-w; v.crossProduct(w); v.dotProduct(w); v.angle(w); v.unitVectorValue('i'); str(v)
M=mk.Matrix([[1,2],[3,4]]); M.add(M); M.multip(2.0); M.multip(M); M.determinant(); M.replace(1,1,5.0); M[0]; M.elem(1,1); str(M); mk.Matrix(3,3)""",
    "PovRay": "mk.PovRay(water())",
    "G16 test1": "f=mk.G16LOGfile(os.path.join(TESTS,'MK_test1.log')); f.getEnergy(); f.getMolecule(); f.getDipole(); f.getHOMO(); f.getLUMO(); f.getOrbitals(); f.getBasis(); f.getMethod(); f.getDate(); str(f); f.getLinkSize()",
    "G16 polar": "f=mk.G16LOGfile(os.path.join(TESTS,'MK_polar.log'), polarAsw=True); fr=f.getNLOFrequency(); f.getAlpha(frequency=fr[0]); f.getBeta(frequency=fr[0]); f.getGamma(frequency=fr[0]); f.getNLO()",
    "G16 thermo": "f=mk.G16LOGfile(os.path.join(TESTS,'MK_Thermo.log'), thermoAsw=True); f.getVibFrequencies(); f.getZPE(); f.getH(); f.getG(); f.getS(); f.get_qTot(); f.get_sigmaR()",
    "G16 links": "[mk.G16LOGfile(os.path.join(TESTS,'MK_link.log'), link=k).getEnergy() for k in (1,2,-1)]",
    "G16 td (no TD data)": "mk.G16LOGfile(os.path.join(TESTS,'MK_test1.log'), tdAsw=True).getTransitions()",
    "Psi4": "f=mk.Psi4OUTfile(os.path.join(TESTS,'MK_Test.out')); f.getMolecule(); f.getMul(); f.getCharge(); str(f)",
    # --- edge cases ------------------------------------------------------------
    "edge: str(empty Molecule)": "str(mk.Molecule())",
    "edge: getMassCenter(empty)": "mk.Molecule().getMassCenter()",
    "edge: alignMolecule(empty)": "mk.Molecule().alignMolecule()",
    "edge: m[10] on 3 atoms": "water()[10].getX()",
    "edge: m[-1]": "water()[-1].getX()",
    "edge: getAtom(0)": "water().getAtom(0)",
    "edge: bondLength out of range": "water().bondLength(0, 7)",
    "edge: removeAtom(10)": "water().removeAtom(10)",
    "edge: RMSD different sizes": "m=water(); n=mk.Molecule(); n.addAtom('O',0,0,0); n.RMSD(m); m.RMSD(n)",
    "edge: moveTail(10)": "water().moveTail(10)",
    "edge: alignBond out of range": "water().alignBond(0, 9)",
    "edge: toGJF zmatrix 1 atom": "m=mk.Molecule(); m.addAtom('H',0,0,0); m.toGJF('h.gjf', zmatrix=True)",
    "edge: toGJF zmatrix empty": "mk.Molecule().toGJF('e.gjf', zmatrix=True)",
    "edge: unknown element 'Xx'": "mk.Atom('Xx',0,0,0).getAtomicNumber()",
    "edge: Atom(200,...)": "mk.Atom(200,0,0,0).getAtomicSymbol()",
    "edge: Point.setCoord('q')": "mk.Point(1,2,3).setCoord('q', 1.0)",
    "edge: Vector3D zero normalize": "mk.Vector3D([0,0,0]).normalize()",
    "edge: Matrix elem out of range": "mk.Matrix([[1,2],[3,4]]).elem(5,5)",
    "edge: Matrix row out of range": "mk.Matrix([[1,2],[3,4]])[7]",
    "edge: Supra getMolecule(5)": "s=mk.SupraMolecule(); s.addMolecule(water()); s.getMolecule(5)",
    "edge: Supra empty massCenter": "mk.SupraMolecule().getMassCenter()",
    "edge: G16 missing file": "mk.G16LOGfile('/nonexistent.log')",
    "edge: G16 getHOMO(-99)": "mk.G16LOGfile(os.path.join(TESTS,'MK_test1.log')).getHOMO(-99)",
    "edge: getitem ref after addAtom": "m=water(); a=m[0]; [m.addAtom('H',i,0,0) for i in range(100)]; a.getX()",
    "edge: iterator after addAtom": "m=water(); it=iter(m); next(it); [m.addAtom('H',i,0,0) for i in range(100)]; next(it).getX()",
    "edge: PovRay empty": "mk.PovRay(mk.Molecule())",
    "edge: normChargePoints(0)": "m=water(); m.addChargePoints(1,1,1,1.0); m.normChargePoints(0); m.getChargePoints()",
}


def run_one(name):
    exec(SETUP + CASES[name], {})


def run_all():
    env = dict(os.environ)
    width = max(len(n) for n in CASES)
    for name in CASES:
        p = subprocess.run([sys.executable, __file__, name], capture_output=True, text=True, env=env, timeout=600)
        err = p.stderr
        if "ERROR: AddressSanitizer" in err:
            kind = err.split("ERROR: AddressSanitizer: ")[1].split()[0]
            status = f"ASAN {kind}"
        elif "runtime error" in err:
            status = "UBSAN " + err.split("runtime error: ")[1].splitlines()[0][:70]
        elif p.returncode < 0:
            status = f"CRASH signal {-p.returncode}"
        elif "Traceback" in err:
            tb = err.split("Traceback")[-1].splitlines()
            exc = [l for l in tb if re.match(r"^[A-Za-z_.]*(Error|Exception)\b", l)]
            status = "PyError " + (exc[-1] if exc else tb[-1])[:80]
        elif p.returncode != 0:
            status = f"EXIT {p.returncode} " + (err.strip().splitlines() or [""])[-1][:60]
        else:
            status = "OK"
        leak = " +LEAK(MoleKing)" if "ERROR: LeakSanitizer" in err and _mk_leak(err) else ""
        if status.startswith("EXIT 1 SUMMARY: AddressSanitizer") and "leaked" in status:
            status = "OK"  # only leak reports, judged separately below
        print(f"{name:{width}s}  {status}{leak}", flush=True)


def _mk_leak(err):
    """True if a leak stack goes through MoleKing sources (not pybind11 import-time records)."""
    import re
    blocks = re.split(r"\n(?=(?:Direct|Indirect) leak of)", err.split("ERROR: LeakSanitizer")[1])[1:]
    own = ("/src/chemicalUnits/", "/src/myMath/", "/src/outputProcess/", "/src/berny/", "/src/main.cpp")
    return any(any(o in b for o in own) and "initialize_generic" not in b and "make_new_python_type" not in b for b in blocks)


if __name__ == "__main__":
    if len(sys.argv) > 1:
        run_one(sys.argv[1])
    else:
        run_all()
