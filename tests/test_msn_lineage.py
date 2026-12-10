"""MSn lineage on both readers: the MS2 an MS3 was taken from, and the recorded scan window.

A hand-written DSSO-style run: MS1 1, CID-MS2 2 and 3 (precursors 1061.27 and 894.41), then HCD-MS3
scans taken from MS2 2. Scan 4 records MS2 2 in spectrumRef; scan 5 records the master MS1 (what some
converters write), so its parent must come from the filter string; scan 6's filter names an MS2
precursor that no earlier MS2 has."""
import base64
import os

import numpy as np

from mzml_utils import spectrum_cache as sc
from mzml_utils.msn import msn_chain, parent_scan
from mzml_utils.reader import MzMLReader


def _arr(values):
    return base64.b64encode(np.asarray(values, dtype="<f8").tobytes()).decode()


def _cv(acc, name, value=""):
    return f'<cvParam cvRef="MS" accession="{acc}" name="{name}" value="{value}"/>'


def _spectrum(idx, scan, level, filt, ref=None, prec_mz=None, window=(120.0, 2000.0)):
    nid = f"controllerType=0 controllerNumber=1 scan={scan}"
    mz, it = [400.0, 500.0], [10.0, 20.0]
    prec = ""
    if level >= 2:
        ref_attr = f' spectrumRef="controllerType=0 controllerNumber=1 scan={ref}"' if ref else ""
        prec = (f'<precursorList count="1"><precursor{ref_attr}><selectedIonList count="1"><selectedIon>'
                + _cv("MS:1000744", "selected ion m/z", prec_mz) + _cv("MS:1000041", "charge state", 2)
                + '</selectedIon></selectedIonList><activation>'
                + _cv("MS:1000133", "collision-induced dissociation")
                + '</activation></precursor></precursorList>')
    arrays = "".join(
        f'<binaryDataArray encodedLength="{len(_arr(v))}">' + _cv("MS:1000523", "64-bit float")
        + _cv("MS:1000576", "no compression") + _cv(acc, name) + f'<binary>{_arr(v)}</binary></binaryDataArray>'
        for v, acc, name in ((mz, "MS:1000514", "m/z array"), (it, "MS:1000515", "intensity array")))
    sw = ('<scanWindowList count="1"><scanWindow>' + _cv("MS:1000501", "scan window lower limit", window[0])
          + _cv("MS:1000500", "scan window upper limit", window[1]) + '</scanWindow></scanWindowList>')
    return (f'<spectrum index="{idx}" id="{nid}" defaultArrayLength="2">' + _cv("MS:1000511", "ms level", level)
            + '<scanList count="1"><scan>'
            + f'<cvParam cvRef="MS" accession="MS:1000016" name="scan start time" value="{scan / 10:.2f}" '
              'unitCvRef="UO" unitAccession="UO:0000031" unitName="minute"/>'
            + _cv("MS:1000512", "filter string", filt) + sw + '</scan></scanList>'
            + f'{prec}<binaryDataArrayList count="2">{arrays}</binaryDataArrayList></spectrum>')


MS3_FILT = "ITMS + c NSI r d Full ms3 1061.27@cid25.00 {}@hcd30.00 [120.00-2000.00]"
SPECS = [
    (1, 1, "FTMS + p NSI Full ms [375.00-1500.00]", None, None, (375.0, 1500.0)),
    (2, 2, "FTMS + c NSI d Full ms2 1061.27@cid25.00 [100.00-2000.00]", 1, 1061.27, (100.0, 2000.0)),
    (3, 2, "FTMS + c NSI d Full ms2 894.41@cid25.00 [100.00-2000.00]", 1, 894.41, (100.0, 2000.0)),
    (4, 3, MS3_FILT.format("1276.14"), 2, 1276.14, (120.0, 2000.0)),
    (5, 3, MS3_FILT.format("1292.12"), 1, 1292.12, (120.0, 2000.0)),
    (6, 3, "ITMS + c NSI r d Full ms3 777.77@cid25.00 500.00@hcd30.00 [120.00-2000.00]", None, 500.0,
     (120.0, 2000.0)),
]
EXPECTED = {1: (None, "ms1_has_no_parent"), 2: (1, "recorded"), 4: (2, "recorded"), 5: (2, "filter_match"),
            6: (None, "no_match_within_60"), 42: (None, "scan_missing")}


def _write(path):
    body = "".join(_spectrum(i, s, lv, f, ref, pm, w) for i, (s, lv, f, ref, pm, w) in enumerate(SPECS))
    path.write_text('<?xml version="1.0" encoding="utf-8"?><mzML xmlns="http://psi.hupo.org/ms/mzml" '
                    f'version="1.1.0"><run id="r"><spectrumList count="{len(SPECS)}">{body}'
                    '</spectrumList></run></mzML>')


def test_msn_chain():
    assert msn_chain(MS3_FILT.format("1276.14")) == [(1061.27, "cid", 25.0), (1276.14, "hcd", 30.0)]
    assert msn_chain("FTMS + p NSI Full ms [375.00-1500.00]") == []


def test_mzml_reader(tmp_path):
    p = tmp_path / "run.mzML"
    _write(p)
    with MzMLReader(str(p)) as r:
        assert {s: parent_scan(r, s) for s in EXPECTED} == EXPECTED
        s4 = r.get_spectrum(4)
        assert (s4.precursor_scan, s4.scan_window_lower, s4.scan_window_upper) == (2, 120.0, 2000.0)
        assert r.get_spectrum(1).precursor_scan == 0


def test_cache_agrees_with_the_mzml(tmp_path):
    p = tmp_path / "run.mzML"
    _write(p)
    db = sc.cache_path_for(str(p))
    os.makedirs(os.path.dirname(db), exist_ok=True)
    sc.build_cache(str(p), db, local_copy=False)
    with sc.SpectrumCache(db, mirror_local=False) as c, MzMLReader(str(p)) as r:
        assert {s: parent_scan(c, s) for s in EXPECTED} == EXPECTED
        for s in (1, 2, 3, 4, 5, 6):
            a, b = c.get_spectrum(s), r.get_spectrum(s)
            assert (a.precursor_scan, a.scan_window_lower, a.scan_window_upper) == \
                   (b.precursor_scan, b.scan_window_lower, b.scan_window_upper)
