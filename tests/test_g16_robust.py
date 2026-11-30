"""G16LOGfile on logs that crashed the reader (B-38).

Each case runs in a child process: before the fix these logs ended Python with a segmentation fault.

  MK_footer.log   MK_test1.log + the 5 lines a cluster job script appends after Gaussian ends
  MK_popnone.log  HF/STO-3G water with Pop=None (no orbital energies printed)
"""
import json
import os
import subprocess
import sys

TESTS = os.path.dirname(os.path.abspath(__file__))


def run(code):
    """Run code in a fresh interpreter; it must print one JSON value. Returns (value or crash marker)."""
    script = "import json, MoleKing as mk\nT = %r\n" % TESTS + code
    child = subprocess.run([sys.executable, "-c", script], capture_output=True, text=True)
    if child.returncode != 0 and "Traceback" not in child.stderr:
        return f"crash (exit {child.returncode})"
    if child.returncode != 0:
        return "error: " + child.stderr.strip().splitlines()[-1]
    return json.loads(child.stdout.strip().splitlines()[-1])


def test_footer_after_termination_is_not_a_link():
    out = run(
        "f = mk.G16LOGfile(T + '/MK_footer.log'); g = mk.G16LOGfile(T + '/MK_test1.log')\n"
        "print(json.dumps([f.getLinkSize(), f.getEnergy() == g.getEnergy(), f.getDipole() == g.getDipole(),"
        " str(f.getMolecule()) == str(g.getMolecule())]))"
    )
    assert out == [1, True, True, True]


def test_log_without_orbitals_loads_and_orbital_getters_raise():
    out = run(
        "f = mk.G16LOGfile(T + '/MK_popnone.log')\n"
        "res = [round(f.getEnergy(), 6), len(f.getMolecule())]\n"
        "for get in (f.getHOMO, f.getLUMO, f.getOrbitals):\n"
        "    try:\n        get(); res.append('no error')\n"
        "    except RuntimeError as e:\n        res.append('no orbital energies' in str(e))\n"
        "print(json.dumps(res))"
    )
    assert out[1] == 3
    assert out[2:] == [True, True, True]


def test_log_without_geometry_raises(tmp_path):
    path = tmp_path / "nogeom.log"
    head = open(os.path.join(TESTS, "MK_test1.log")).read().splitlines()[:20]
    path.write_text("\n".join(head) + "\n Normal termination of Gaussian 16 at Fri Feb  2 15:40:16 2024.\n")
    out = run(
        f"try:\n    mk.G16LOGfile({str(path)!r}); print(json.dumps('no error'))\n"
        "except RuntimeError as e:\n    print(json.dumps(str(e)))"
    )
    assert "no molecular geometry" in out


def test_multi_step_logs_keep_their_links():
    out = run(
        "print(json.dumps([[mk.G16LOGfile(T + '/' + n, link=k).getEnergy() for k in (1, 2)] + "
        "[mk.G16LOGfile(T + '/' + n).getLinkSize()] for n in ('MK_link.log', 'MK_link2.log')]))"
    )
    assert out[0] == [-155.045622249, -154.96646388, 2]
    assert out[1][2] == 2
