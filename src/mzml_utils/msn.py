"""MSn lineage: which MS(n-1) scan an MS2 or MS3 scan was taken from.

DSSO-type MS2-MS3 acquisitions (and SPS-MS3) fragment a fragment: the MS3 scan's precursor is an
ion of a particular MS2 scan. ``Spectrum.precursor_scan`` holds the scan the mzML precursor element
records (``spectrumRef``). Converters differ in what they record there for an MS3 (the parent MS2,
or the master MS1), so :func:`parent_scan` checks the level and falls back to the filter string.

    >>> msn_chain("ITMS + c NSI r d Full ms3 1061.27@cid25.00 1276.14@hcd30.00 [120.00-2000.00]")
    [(1061.27, 'cid', 25.0), (1276.14, 'hcd', 30.0)]

Works on any reader with ``get_spectrum(scan)`` (``MzMLReader``, ``SpectrumCache``).
"""
from __future__ import annotations

import re
from typing import List, Optional, Tuple

_STEP = re.compile(r"([\d.]+)@([a-z]+)([\d.]+)")


def msn_chain(filter_string: str) -> List[Tuple[float, str, float]]:
    """Precursor m/z, activation and energy of every isolation step in a Thermo filter string."""
    fs = (filter_string or "").lower()
    m = re.search(r"\bms(\d+)\b(.*?)(\[|$)", fs)
    if not m:
        return []
    return [(float(a), b, float(c)) for a, b, c in _STEP.findall(m.group(2))]


def parent_scan(reader, scan_num: int, max_lookback: int = 60,
                tol_mz: float = 0.02) -> Tuple[Optional[int], str]:
    """(parent scan, source) for an MSn scan, n >= 2: the MS(n-1) scan it was taken from.

    * ``'recorded'``: ``precursor_scan`` exists and has ``ms_level == n - 1``.
    * ``'filter_match'``: otherwise the nearest earlier MS(n-1) scan whose own last isolation m/z
      equals this scan's previous-stage m/z in its filter string (within ``tol_mz``; filter strings
      round to 2 decimals). For n == 2 this is the nearest earlier MS1.
    * ``(None, reason)`` when neither holds: ``scan_missing``, ``ms1_has_no_parent``,
      ``no_match_within_<max_lookback>``.
    """
    sp = reader.get_spectrum(scan_num)
    if sp is None:
        return None, "scan_missing"
    n = int(sp.ms_level or 0)
    if n < 2:
        return None, "ms1_has_no_parent"
    ref = int(getattr(sp, "precursor_scan", 0) or 0)
    if ref:
        rs = reader.get_spectrum(ref)
        if rs is not None and int(rs.ms_level or 0) == n - 1:
            return ref, "recorded"
    chain = msn_chain(sp.filter_string)
    want = chain[-2][0] if n >= 3 and len(chain) >= 2 else None
    s = scan_num - 1
    while s > 0 and scan_num - s <= max_lookback:
        cand = reader.get_spectrum(s)
        if cand is not None and int(cand.ms_level or 0) == n - 1:
            if n == 2:
                return s, "filter_match"
            cc = msn_chain(cand.filter_string)
            last = cc[-1][0] if cc else (cand.precursor_mz or 0.0)
            if want is not None and abs(last - want) <= tol_mz:
                return s, "filter_match"
        s -= 1
    return None, f"no_match_within_{max_lookback}"
