"""mzml_utils.identity: the three questions asked before a spectrum is drawn or scored.

Synthetic cache, no mzML, no network. The run has two HCD events of the same precursor (scans 2
and 8), each with its own EThcD scans, so "same m/z a few scans later" and "triggered from this
scan" give different answers, which is the case the gate exists for.
"""
import numpy as np
import pytest

from mzml_utils import identity as idn
from mzml_utils import spectrum_cache as sc
from mzml_utils.constants import NEUTRON_MASS
from mzml_utils.reader import Spectrum

RUN = "runA_1"


def _mk(scan, level, act, iso=0.0, charge=0):
    return Spectrum(
        scan_num=scan, mz=np.array([126.05, 204.09, 500.0 + scan]), intensity=np.array([9.0, 5.0, 1.0]),
        ms_level=level, rt=float(scan), filter_string=f"FTMS + c NSI {act}", activation_type=act,
        precursor_mz=iso, precursor_charge=charge, isolation_window_target=iso,
        isolation_window_lower=0.7, isolation_window_upper=0.7)


def _build(tmp_path, source=f"/data/{RUN}.mzML", title_run=RUN, name="x.spectra.db"):
    """scan: 1 MS1 | 2 HCD 800.5/3+ | 3 HCD 650.2/2+ | 4,5 EThcD of 2 | 6 EThcD of 3 | 7 MS1 |
    8 HCD 800.5/3+ again | 9 EThcD of 8 | 10 HCD 500.0/2+, no child | 11 EThcD 500.0/2+, no record |
    12 EThcD 700.0/2+, no record (another precursor)."""
    db = str(tmp_path / name)
    conn = sc.open_db(db)
    rows = [(1, 1, "MS1", 0.0, 0, None), (2, 2, "HCD", 800.5, 3, None), (3, 2, "HCD", 650.2, 2, None),
            (4, 2, "EThcD", 800.5, 3, 2), (5, 2, "EThcD", 800.5, 3, 2), (6, 2, "EThcD", 650.2, 2, 3),
            (7, 1, "MS1", 0.0, 0, None), (8, 2, "HCD", 800.5, 3, None), (9, 2, "EThcD", 800.5, 3, 8),
            (10, 2, "HCD", 500.0, 2, None), (11, 2, "EThcD", 500.0, 2, None),
            (12, 2, "EThcD", 700.0, 2, None)]
    for scan, level, act, iso, z, master in rows:
        raw = {"spectrum title": f'{title_run}.{scan}.{scan}.{z} File:"{title_run}.raw"'} if title_run else {}
        if master is not None:
            raw["master scan number"] = float(master)
        sc.insert_scan(conn, _mk(scan, level, act, iso, z), extras=dict(raw_meta=raw))
    sc.set_meta(conn, schema_version=sc.SCHEMA_VERSION, source_mzml=source, n_scans=len(rows))
    conn.commit()
    conn.close()
    return sc.SpectrumCache(db, mirror_local=False)


@pytest.fixture
def cache(tmp_path):
    c = _build(tmp_path)
    yield c
    c.close()


def test_right_spectrum_and_its_own_children_pass(cache):
    rep = idn.check_identity(cache, f"{RUN}.2.2.3", observed_mz=800.5, child_scans=[4, 5],
                             child_activations=("EThcD", "ETD"))
    assert rep.ok and rep.status == idn.PASS and rep.reasons() == []
    assert rep.as_dict()["pairs"] == {4: "pass", 5: "pass"}
    assert idn.require_identity(cache, f"{RUN}.2.2.3", observed_mz=800.5, child_scans=[4, 5]).ok


def test_another_run_fails_and_a_shared_prefix_is_not_the_same_run(cache):
    assert idn.check_file(cache, "runB.2.2.3").status == idn.FAIL
    # runA_1 is not runA_10, and not runA either
    assert idn.check_file(cache, "runA_10.2.2.3").status == idn.FAIL
    assert idn.check_file(cache, "runA.2.2.3").status == idn.FAIL
    rep = idn.check_identity(cache, "runA_10.2.2.3", observed_mz=800.5)
    assert not rep.ok and rep.reasons()[0].startswith("file fail")


def test_a_calibrated_copy_of_the_named_run_passes(tmp_path):
    c = _build(tmp_path, source=f"/data/{RUN}_calibrated.mzML", title_run=None)
    assert idn.check_file(c, f"{RUN}.2.2.3").status == idn.PASS
    c.close()


def test_the_cache_answers_from_its_recorded_source_not_its_own_file_name(tmp_path):
    c = _build(tmp_path, source="/data/runB.mzML", title_run=None, name=f"{RUN}.spectra.db")
    assert idn.source_name(c) == "runB"
    assert idn.check_file(c, f"{RUN}.2.2.3").status == idn.FAIL
    c.close()


def test_a_scan_title_of_another_run_fails_even_when_the_source_name_agrees(tmp_path):
    c = _build(tmp_path, title_run="runB")
    chk = idn.check_file(c, f"{RUN}.2.2.3")
    assert chk.status == idn.FAIL and "title" in chk.reason
    c.close()


def test_no_recorded_source_and_no_title_is_unverifiable(tmp_path):
    c = _build(tmp_path, source=None, title_run=None)
    assert idn.check_file(c, f"{RUN}.2.2.3").status == idn.UNVERIFIABLE
    c.close()


def test_precursor_charge_and_mz_must_be_the_scans_own(cache):
    assert idn.check_precursor(cache, 2, charge=3, observed_mz=800.5).status == idn.PASS
    assert idn.check_precursor(cache, 2, charge=2, observed_mz=800.5).status == idn.FAIL
    # the neighbouring HCD scan of another precursor
    assert idn.check_precursor(cache, 3, charge=3, observed_mz=800.5).status == idn.FAIL
    assert idn.check_precursor(cache, 2, charge=3, observed_mz=800.9).status == idn.FAIL
    assert idn.check_precursor(cache, 99, charge=3, observed_mz=800.5).status == idn.FAIL
    assert idn.check_precursor(cache, 1, charge=3, observed_mz=800.5).status == idn.FAIL   # an MS1 scan
    assert idn.check_precursor(cache, 2).status == idn.UNVERIFIABLE


def test_a_whole_isotope_spacing_is_the_same_precursor(cache):
    chk = idn.check_precursor(cache, 2, charge=3, observed_mz=800.5 - NEUTRON_MASS / 3)
    assert chk.status == idn.PASS and chk.detail["isotope_offset"] == 1
    assert idn.check_precursor(cache, 2, charge=3, observed_mz=800.5 - 0.5 * NEUTRON_MASS / 3).status == idn.FAIL
    assert idn.check_precursor(cache, 2, charge=3, observed_mz=800.5 - 5 * NEUTRON_MASS / 3).status == idn.FAIL


def test_same_precursor_later_event_is_not_this_scans_child(cache):
    """Scan 9 has the m/z and charge of scan 2 and was triggered from scan 8."""
    chk = idn.check_pair(cache, 2, 9)
    assert chk.status == idn.FAIL and "scan 8" in chk.reason
    assert chk.detail["same_isolation_target"] and chk.detail["same_charge"]
    assert idn.check_pair(cache, 2, 6).status == idn.FAIL
    assert idn.check_pair(cache, 8, 9).status == idn.PASS
    with pytest.raises(idn.IdentityError) as err:
        idn.require_identity(cache, f"{RUN}.2.2.3", observed_mz=800.5, child_scans=[9])
    assert "triggered from scan 8" in str(err.value) and err.value.report.file.passed


def test_no_trigger_record_is_unverifiable_and_never_ok(cache):
    chk = idn.check_pair(cache, 10, 11)
    assert chk.status == idn.UNVERIFIABLE
    rep = idn.check_identity(cache, f"{RUN}.10.10.2", observed_mz=500.0, child_scans=[11])
    assert rep.status == idn.UNVERIFIABLE and not rep.ok
    with pytest.raises(idn.IdentityError):
        idn.require_identity(cache, f"{RUN}.10.10.2", observed_mz=500.0, child_scans=[11])


def test_no_record_and_another_precursor_is_a_fail_not_unverifiable(cache):
    # Without a record the pair cannot be shown, but a scan isolated at another m/z cannot be the
    # dependent scan at all: it must not pass an "allow unverified" override.
    chk = idn.check_pair(cache, 10, 12)
    assert chk.status == idn.FAIL and "another m/z or charge" in chk.reason
    chk = idn.check_pair(cache, 2, 10)                     # an HCD scan of another precursor, no record
    assert chk.status == idn.FAIL
    rep = idn.check_identity(cache, f"{RUN}.10.10.2", observed_mz=500.0, child_scans=[12])
    assert rep.status == idn.FAIL


def test_child_activation_can_be_required(cache):
    assert idn.check_pair(cache, 2, 4, child_activations=("EThcD", "ETD")).status == idn.PASS
    assert idn.check_pair(cache, 2, 4, child_activations=("CID",)).status == idn.FAIL


def test_triggered_children_reads_the_instruments_record(cache):
    assert idn.master_scan(cache, 4) == 2 and idn.master_scan(cache, 2) is None
    assert idn.triggered_children(cache, 2) == ([4, 5], True)
    assert idn.triggered_children(cache, 8) == ([9], True)
    # an HCD scan with no dependent scan, in a file that does keep trigger records
    assert idn.triggered_children(cache, 3, lookahead=2) == ([], True)
    assert idn.triggered_children(cache, 10) == ([], False)
