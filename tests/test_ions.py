"""Tests for the ions module."""

import numpy as np
import pytest

from mzml_utils.ions import (
    ppm_error,
    da_error,
    within_tolerance,
    find_ion,
    search_ions,
    ion_rank,
)


class TestPpmError:
    def test_zero_error(self):
        assert ppm_error(500.0, 500.0) == pytest.approx(0.0)

    def test_positive_error(self):
        # 500.001 vs 500.0 => 2 ppm
        assert ppm_error(500.001, 500.0) == pytest.approx(2.0)

    def test_negative_error(self):
        assert ppm_error(499.999, 500.0) == pytest.approx(-2.0)


class TestDaError:
    def test_zero(self):
        assert da_error(204.0864, 204.0864) == pytest.approx(0.0)

    def test_positive(self):
        assert da_error(204.09, 204.0864) == pytest.approx(0.0036, abs=1e-4)


class TestWithinTolerance:
    def test_ppm_within(self):
        assert within_tolerance(500.005, 500.0, 20, 'ppm') is True

    def test_ppm_outside(self):
        assert within_tolerance(500.1, 500.0, 20, 'ppm') is False

    def test_da_within(self):
        assert within_tolerance(204.1, 204.0864, 0.1, 'Da') is True

    def test_da_outside(self):
        assert within_tolerance(204.3, 204.0864, 0.1, 'Da') is False

    def test_invalid_unit(self):
        with pytest.raises(ValueError):
            within_tolerance(500.0, 500.0, 10, 'amu')


class TestFindIon:
    @pytest.fixture
    def spectrum(self):
        mz = np.array([100.0, 204.087, 300.0, 500.0])
        intensity = np.array([1000.0, 5000.0, 2000.0, 3000.0])
        return mz, intensity

    def test_found(self, spectrum):
        mz, ints = spectrum
        result = find_ion(mz, ints, 204.0864, tolerance=0.1, unit='Da')
        assert result is not None
        assert result['mz'] == pytest.approx(204.087)
        assert result['intensity'] == pytest.approx(5000.0)
        assert abs(result['ppm_error']) < 50

    def test_not_found(self, spectrum):
        mz, ints = spectrum
        result = find_ion(mz, ints, 600.0, tolerance=0.1, unit='Da')
        assert result is None

    def test_empty_spectrum(self):
        result = find_ion(np.array([]), np.array([]), 204.0864, 0.1, 'Da')
        assert result is None

    def test_ppm_tolerance(self, spectrum):
        mz, ints = spectrum
        result = find_ion(mz, ints, 204.0864, tolerance=20, unit='ppm')
        assert result is not None

    def test_ppm_tolerance_too_tight(self, spectrum):
        mz, ints = spectrum
        # 204.087 vs 204.0864: ~2.9 ppm, so 1 ppm should miss
        result = find_ion(mz, ints, 204.0864, tolerance=1, unit='ppm')
        assert result is None


class TestSearchIons:
    def test_multiple_ions(self):
        mz = np.array([138.055, 144.065, 168.065, 186.076, 204.086, 500.0])
        ints = np.array([100, 200, 300, 400, 500, 1000])
        ion_list = {
            'HexNAc': 204.0864,
            'HexNAc-H2O': 186.0760,
            'missing': 700.0,
        }
        results = search_ions(mz, ints, ion_list, tolerance=0.1, unit='Da')
        assert results['HexNAc'] is not None
        assert results['HexNAc-H2O'] is not None
        assert results['missing'] is None

    def test_rel_threshold(self):
        mz = np.array([204.086, 500.0])
        ints = np.array([10.0, 1000.0])
        results = search_ions(mz, ints, {'HexNAc': 204.0864},
                              tolerance=0.1, unit='Da', rel_threshold=5.0)
        assert results['HexNAc'] is not None
        assert results['HexNAc']['above_threshold'] is False
        assert results['HexNAc']['rel_intensity'] == pytest.approx(1.0)


class TestIonRank:
    def test_rank(self):
        mz = np.array([100.0, 204.086, 300.0, 500.0])
        ints = np.array([1000.0, 5000.0, 2000.0, 3000.0])
        rank = ion_rank(mz, ints, 204.0864, tolerance=0.1, unit='Da')
        assert rank == 1  # most intense

    def test_not_found(self):
        mz = np.array([100.0, 200.0])
        ints = np.array([1000.0, 2000.0])
        assert ion_rank(mz, ints, 500.0, tolerance=0.1, unit='Da') is None


class TestNeuGcOxonium:
    """NeuGc oxonium ions, added 2026-09-10.

    These exist so a NeuGc-containing glycan can be *detected* when the search
    database has no NeuGc in it, which is the usual case for human samples.
    Without them the two Urminsky Table 1 ambiguities below are unresolvable.
    """

    def test_present_in_table(self):
        from mzml_utils.constants import OXONIUM_IONS
        assert OXONIUM_IONS['NeuGc'] == pytest.approx(308.0976, abs=1e-4)
        assert OXONIUM_IONS['NeuGc-H2O'] == pytest.approx(290.0870, abs=1e-4)

    def test_neugc_is_neugc_residue_plus_proton(self):
        from mzml_utils.constants import OXONIUM_IONS, PROTON, H2O
        neugc_residue = 307.090331
        assert OXONIUM_IONS['NeuGc'] == pytest.approx(neugc_residue + PROTON, abs=2e-4)
        assert OXONIUM_IONS['NeuGc-H2O'] == pytest.approx(
            neugc_residue - H2O + PROTON, abs=2e-4
        )

    def test_resolves_the_two_ambiguities_it_exists_for(self):
        # F1G1 vs H1S1 are EXACTLY isobaric -- no mass measurement separates
        # them at any resolution, so the oxonium is the only discriminant.
        hex_, hexnac, fuc = 162.052824, 203.079373, 146.057909
        neuac, neugc = 291.095417, 307.090331
        assert (fuc + neugc) == pytest.approx(hex_ + neuac, abs=1e-4)
        # G1 vs H1F1 differ by 1.0204 Da, one Fuc/NeuAc swap away from a
        # neutron -- i.e. reachable through a monoisotope error.
        assert (hex_ + fuc) - neugc == pytest.approx(1.0204, abs=1e-3)

    def test_separated_from_neuac_ions_at_20ppm(self):
        # 292.1027 vs 290.0870 and 308.0976 vs 274.0921/292.1027: the point is
        # that a search window around one never catches the other.
        from mzml_utils.constants import OXONIUM_IONS as O
        pairs = [('NeuAc', 'NeuGc'), ('NeuAc', 'NeuGc-H2O'),
                 ('NeuAc-H2O', 'NeuGc'), ('NeuAc-H2O', 'NeuGc-H2O')]
        for a, b in pairs:
            assert abs(ppm_error(O[a], O[b])) > 20.0, f"{a} and {b} too close"


# Elemental formulas of the sugar residues (free sugar minus H2O) and isotope masses (NIST, Atomic
# Weights and Isotopic Compositions). Written out here on purpose: importing the package's own
# masses would let one wrong entry pass its own test.
_ISO = {"C": 12.0, "H": 1.00782503223, "N": 14.00307400443, "O": 15.99491461957}
_PROTON = 1.00782503223 - 0.000548579909065
_SUGAR = {"HexNAc": (8, 13, 1, 5), "Hex": (6, 10, 0, 5), "Fuc": (6, 10, 0, 4),
          "NeuAc": (11, 17, 1, 8), "NeuGc": (11, 17, 1, 9)}


def _oxonium_from_formula(waters_lost=0, **sugars):
    """m/z of the 1+ B-type ion: residue formulas, minus any water lost, plus one proton."""
    c, h, n, o = (sum(_SUGAR[s][i] * k for s, k in sugars.items()) for i in range(4))
    h, o = h - 2 * waters_lost, o - waters_lost
    return c * _ISO["C"] + h * _ISO["H"] + n * _ISO["N"] + o * _ISO["O"] + _PROTON


@pytest.mark.parametrize("name, waters_lost, sugars", [
    ("Hex", 0, dict(Hex=1)),
    ("HexNAc", 0, dict(HexNAc=1)),
    ("HexNAc-H2O", 1, dict(HexNAc=1)),
    ("HexNAc-2H2O", 2, dict(HexNAc=1)),
    ("NeuAc", 0, dict(NeuAc=1)),
    ("NeuAc-H2O", 1, dict(NeuAc=1)),
    ("NeuGc", 0, dict(NeuGc=1)),
    ("NeuGc-H2O", 1, dict(NeuGc=1)),
    ("HexNAc-Fuc", 0, dict(HexNAc=1, Fuc=1)),
    ("HexNAc-Hex", 0, dict(HexNAc=1, Hex=1)),
    ("HexNAc-Hex-Fuc", 0, dict(HexNAc=1, Hex=1, Fuc=1)),
    ("HexNAc-Hex-NeuAc", 0, dict(HexNAc=1, Hex=1, NeuAc=1)),
    ("di-LacNAc", 0, dict(HexNAc=2, Hex=2)),
    ("tri-LacNAc", 0, dict(HexNAc=3, Hex=3)),
    ("tetra-LacNAc", 0, dict(HexNAc=4, Hex=4)),
])
def test_oxonium_table_matches_elemental_formulas(name, waters_lost, sugars):
    """Every pure-sugar oxonium ion agrees with its formula within 0.001 Da.

    HexNAc-Fuc was 350.1340 until 2026-12-26; the formula gives 350.1446 (30 ppm), outside a
    20 ppm window. 0.001 Da allows the table's rounding (at most 0.3 mDa) and nothing more.
    """
    from mzml_utils.constants import OXONIUM_IONS
    assert OXONIUM_IONS[name] == pytest.approx(
        _oxonium_from_formula(waters_lost, **sugars), abs=1e-3)


@pytest.mark.parametrize("name, c, h, n, o, c13, n15", [
    ("TMT6plex", 8, 20, 1, 2, 4, 1),                 # the TMT6/10/11 tag; TMTpro is 304.2071
    ("HexNAc", 8, 13, 1, 5, 0, 0),
    ("Carbamidomethyl", 2, 3, 1, 1, 0, 0),
    ("Oxidation", 0, 0, 0, 1, 0, 0),
])
def test_modification_masses_match_elemental_formulas(name, c, h, n, o, c13, n15):
    """With the TMTpro mass in place of TMT6plex, every test here still passed until 2026-12-26."""
    from mzml_utils.constants import MOD_MASSES
    want = (c * 12.0 + h * 1.00782503207 + n * 14.0030740048 + o * 15.99491461956
            + c13 * 13.0033548378 + n15 * 15.0001088982)
    assert MOD_MASSES[name] == pytest.approx(want, abs=1e-4)
