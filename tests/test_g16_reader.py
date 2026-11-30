"""Regression record of G16LOGfile results for the test logs (B-28).

Values parsed by the reader on 2026-11-30; any change to readLOGFile (e.g. the targeted reader, backlog B-39)
must reproduce them exactly.
"""
import os

import pytest

from MoleKing import G16LOGfile

TESTS = os.path.dirname(os.path.abspath(__file__))

# energy, |dipole|, HOMO, LUMO, method, basis, molecule, number of links
EXPECTED = {
    "MK_test1.log": (-155.045622249, 1.8039, -0.27816, 0.00023, "B3LYP", "6-31+G(d) (6D, 7F)", "Molecule C_{2}H_{6}O_{1}, with charge 0 and multiplicity 1", 1),
    "MK_orbitals.log": (-155.045608627, 1.7979, -0.27814, 0.00034, "B3LYP", "6-31+G(d) (6D, 7F)", "Molecule C_{2}H_{6}O_{1}, with charge 0 and multiplicity 1", 1),
    "MK_link.log": (-154.96646388, 1.8561, -0.34249, 0.0323, "CAM-B3LYP", "6-31+G(d) (6D, 7F)", "Molecule C_{2}H_{6}O_{1}, with charge 0 and multiplicity 1", 2),
    "MK_link2.log": (-76.4220916259, 2.1732, -0.31919, 0.02737, "B3LYP", "6-31+G(d) (6D, 7F)", "Molecule O_{1}H_{2}, with charge 0 and multiplicity 1", 2),
    "MK_polar.log": (-10405.2934019, 3.2697, -0.42584, 0.0008, "LC-BLYP", "6-31++G(d,p) (6D, 7F)", "Molecule C_{48}O_{8}F_{80}H_{2}, with charge 0 and multiplicity 1", 1),
    "MK_Thermo.log": (-76.4720651813, 2.6303, -0.32617, -0.00625, "B3LYP", "6-311++G(d,p) (5D, 7F)", "Molecule O_{1}H_{2}, with charge 0 and multiplicity 1", 2),
    "MK_footer.log": (-155.045622249, 1.8039, -0.27816, 0.00023, "B3LYP", "6-31+G(d) (6D, 7F)", "Molecule C_{2}H_{6}O_{1}, with charge 0 and multiplicity 1", 1),
}
FLAGS = {"MK_polar.log": dict(polarAsw=True), "MK_Thermo.log": dict(thermoAsw=True)}


@pytest.mark.parametrize("name", sorted(EXPECTED))
def test_reader_results_unchanged(name):
    f = G16LOGfile(os.path.join(TESTS, name), **FLAGS.get(name, {}))
    got = (f.getEnergy(), f.getDipole(), f.getHOMO(), f.getLUMO(), f.getMethod(), f.getBasis(),
           str(f.getMolecule()), int(f.getLinkSize()))
    assert got == EXPECTED[name]
