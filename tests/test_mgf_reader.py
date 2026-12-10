"""MGFReader: deposited peak lists through open_spectra, with the gaps of the format made explicit."""
import numpy as np
import pytest

from mzml_utils import open_spectra
from mzml_utils.mgf import MGFReader, scan_from_title

BLOCK = """BEGIN IONS
TITLE={title}
{extra}PEPMASS={pm} 12345.0
CHARGE={z}+
RTINSECONDS=600.0
{peaks}
END IONS
"""


def _mgf(path, blocks):
    path.write_text("".join(BLOCK.format(**b) for b in blocks))
    return path


def _b(title, peaks, z=3, pm=700.5, extra=""):
    return dict(title=title, z=z, pm=pm, extra=extra, peaks="\n".join(f"{m} {i}" for m, i in peaks))


def test_scan_from_title():
    assert scan_from_title("Run-1_2019.38057.38057.6.0.dta") == 38057
    assert scan_from_title("Run.1200.1200.2") == 1200
    assert scan_from_title("controllerType=0 controllerNumber=1 scan=77") == 77
    assert scan_from_title("anything", "512") == 512
    assert scan_from_title("Run.12.13.2") is None          # a scan range, not one scan
    assert scan_from_title("no number here") is None


def test_open_spectra_returns_the_same_interface(tmp_path):
    p = _mgf(tmp_path / "x.mgf", [_b("R.10.10.3.0.dta", [(300.0, 5.0), (200.0, 7.0)]),
                                  _b("R.11.11.2.0.dta", [(150.0, 1.0)], z=2, pm=500.25)])
    with open_spectra(str(p)) as r:
        assert isinstance(r, MGFReader) and len(r) == 2
        s = r.get_spectrum(10)
        assert s.scan_num == 10 and s.ms_level == 2 and s.precursor_charge == 3
        assert s.precursor_mz == pytest.approx(700.5) and s.precursor_intensity == pytest.approx(12345.0)
        assert s.rt == pytest.approx(10.0)                    # minutes
        assert list(s.mz) == [200.0, 300.0] and list(s.intensity) == [7.0, 5.0]   # sorted by m/z
        assert r.get_spectrum(99) is None
        assert [x.scan_num for x in r.iter_spectra()] == [10, 11]
        assert list(r.iter_spectra(ms_level=1)) == []


def test_repeated_title_must_carry_identical_peaks(tmp_path):
    same = _mgf(tmp_path / "same.mgf", [_b("R.5.5.2.0.dta", [(100.0, 1.0)])] * 2)
    with MGFReader(str(same)) as r:
        assert len(r) == 1 and np.array_equal(r.get_spectrum(5).mz, [100.0])
    diff = _mgf(tmp_path / "diff.mgf", [_b("R.5.5.2.0.dta", [(100.0, 1.0)]), _b("R.5.5.2.0.dta", [(101.0, 1.0)])])
    with MGFReader(str(diff)) as r, pytest.raises(ValueError):
        r.get_spectrum(5)


def test_one_scan_under_two_charges(tmp_path):
    p = _mgf(tmp_path / "z.mgf", [_b("R.7.7.3.0.dta", [(100.0, 1.0)], z=3),
                                  _b("R.7.7.4.0.dta", [(100.0, 1.0)], z=4)])
    with MGFReader(str(p)) as r:
        assert r.titles_for_scan(7) == ["R.7.7.3.0.dta", "R.7.7.4.0.dta"]
        assert r.get_spectrum(7).precursor_charge == 3
        assert r.get_by_title("R.7.7.4.0.dta").precursor_charge == 4
