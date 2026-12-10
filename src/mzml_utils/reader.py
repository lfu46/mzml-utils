"""
mzML file reading with indexed and sequential access.

Provides a clean abstraction over pyteomics mzML parsing with
scan metadata extraction and activation type classification.
"""

from __future__ import annotations

import numpy as np
from dataclasses import dataclass, field
from typing import Dict, Generator, List, Optional, Tuple

from pyteomics import mzml


@dataclass
class Spectrum:
    """Container for a single mass spectrum."""
    scan_num: int
    mz: np.ndarray
    intensity: np.ndarray
    ms_level: int = 0
    rt: float = 0.0
    filter_string: str = ""
    precursor_mz: float = 0.0
    precursor_charge: int = 0
    precursor_intensity: float = 0.0
    activation_type: str = ""
    tic: float = 0.0
    base_peak_mz: float = 0.0
    base_peak_intensity: float = 0.0
    isolation_window_target: float = 0.0
    isolation_window_lower: float = 0.0
    isolation_window_upper: float = 0.0
    ion_injection_time: float = 0.0
    """Trap fill time in ms; 0.0 when the instrument did not report it.

    Instruments cap this **per scan type** -- on an Orbitrap Eclipse, MS1, HCD and
    EThcD each carry their own maximum -- so a figure pooled across scan types is
    meaningless. Group by ``activation_type`` before summarising.
    """
    precursor_scan: int = 0
    """Scan the first precursor element records (``spectrumRef``); 0 when absent.

    For an MS2 this is the MS1 the precursor was picked from. For an MS3 converters differ (the
    parent MS2, or the master MS1): use ``mzml_utils.msn.parent_scan`` for the lineage.
    """
    scan_window_lower: float = 0.0
    scan_window_upper: float = 0.0
    """Recorded scan range (``scan window lower/upper limit``); 0.0 when absent. An ion below
    ``scan_window_lower`` could not be recorded, so its absence is not evidence."""

    @property
    def n_peaks(self) -> int:
        return len(self.mz)

    @property
    def isolation_width(self) -> float:
        """Total isolation window width in Da."""
        return self.isolation_window_lower + self.isolation_window_upper


def classify_activation(filter_string: str) -> str:
    """
    Classify the activation type from an instrument filter string.

    Args:
        filter_string: Raw filter string from the mzML scan metadata.

    Returns:
        One of 'MS1', 'HCD', 'EThcD', 'ETD', 'CID', or 'other'.
    """
    fs = filter_string.lower()
    if 'ms ' in fs and 'ms2' not in fs and '@' not in fs:
        return 'MS1'
    if '@etd' in fs and '@hcd' in fs:
        return 'EThcD'
    if '@etd' in fs:
        return 'ETD'
    if '@hcd' in fs:
        return 'HCD'
    if '@cid' in fs:
        return 'CID'
    return 'other'


def _parse_scan_num(spec: dict) -> int:
    """Extract scan number from a pyteomics spectrum dict."""
    scan_id = spec.get('id', '')
    if 'scan=' in scan_id:
        return int(scan_id.split('scan=')[-1])
    return 0


def _scan_num_from_ref(ref: Optional[str]) -> Optional[int]:
    """Scan number from a nativeID such as 'controllerType=0 controllerNumber=1 scan=1234'."""
    if ref and "scan=" in ref:
        try:
            return int(ref.split("scan=")[-1].split()[0])
        except ValueError:
            return None
    return None


def _extract_spectrum(spec: dict) -> Spectrum:
    """Convert a pyteomics spectrum dict to a Spectrum object."""
    scan_num = _parse_scan_num(spec)
    ms_level = spec.get('ms level', 0)

    mz_array = spec.get('m/z array', np.array([]))
    int_array = spec.get('intensity array', np.array([]))

    rt = 0.0
    filter_string = ''
    inj_time = 0.0
    sw_lo = sw_hi = 0.0
    if 'scanList' in spec and 'scan' in spec['scanList']:
        scan_info = spec['scanList']['scan'][0]
        sw = ((scan_info.get('scanWindowList') or {}).get('scanWindow') or [{}])[0]
        sw_lo = float(sw.get('scan window lower limit') or 0.0)
        sw_hi = float(sw.get('scan window upper limit') or 0.0)
        rt_val = scan_info.get('scan start time')
        if rt_val is not None:
            rt = float(rt_val)
        filter_string = scan_info.get('filter string', '')
        inj_val = scan_info.get('ion injection time')
        if inj_val is not None:
            inj_time = float(inj_val)

    prec_mz = 0.0
    prec_charge = 0
    prec_intensity = 0.0
    iso_target = 0.0
    iso_lower = 0.0
    iso_upper = 0.0
    prec_scan = 0
    if 'precursorList' in spec:
        prec = spec['precursorList']['precursor'][0]
        prec_scan = _scan_num_from_ref(prec.get('spectrumRef')) or 0
        if 'selectedIonList' in prec:
            sel_ion = prec['selectedIonList']['selectedIon'][0]
            prec_mz = float(sel_ion.get('selected ion m/z', 0))
            prec_charge = int(sel_ion.get('charge state', 0))
            prec_intensity = float(sel_ion.get('peak intensity', 0))
        if 'isolationWindow' in prec:
            iso_win = prec['isolationWindow']
            iso_target = float(iso_win.get('isolation window target m/z', 0))
            iso_lower = float(iso_win.get('isolation window lower offset', 0))
            iso_upper = float(iso_win.get('isolation window upper offset', 0))

    if ms_level == 1:
        act_type = 'MS1'
    else:
        act_type = classify_activation(filter_string)

    return Spectrum(
        scan_num=scan_num,
        mz=mz_array,
        intensity=int_array,
        ms_level=ms_level,
        rt=rt,
        filter_string=filter_string,
        precursor_mz=prec_mz,
        precursor_charge=prec_charge,
        precursor_intensity=prec_intensity,
        activation_type=act_type,
        tic=float(spec.get('total ion current', 0)),
        base_peak_mz=float(spec.get('base peak m/z', 0)),
        base_peak_intensity=float(spec.get('base peak intensity', 0)),
        isolation_window_target=iso_target,
        isolation_window_lower=iso_lower,
        isolation_window_upper=iso_upper,
        ion_injection_time=inj_time,
        precursor_scan=prec_scan,
        scan_window_lower=sw_lo,
        scan_window_upper=sw_hi,
    )


class MzMLReader:
    """
    Read mzML files with indexed or sequential access.

    Args:
        path: Path to the mzML file.
        use_index: Whether to use indexed access (default True).
            Set to False for sequential-only reading of non-indexed files.

    Example::

        reader = MzMLReader("experiment.mzML")
        spec = reader.get_spectrum(1234)
        print(spec.mz, spec.intensity, spec.precursor_mz)
        reader.close()

        # Or as a context manager:
        with MzMLReader("experiment.mzML") as reader:
            for spec in reader.iter_spectra():
                print(spec.scan_num, spec.activation_type)
    """

    def __init__(self, path: str, use_index: bool = True):
        self.path = path
        self._use_index = use_index
        self._reader = mzml.MzML(path, use_index=use_index)

    def close(self):
        """Close the underlying file reader."""
        if hasattr(self._reader, 'close'):
            self._reader.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def get_spectrum(self, scan_num: int) -> Optional[Spectrum]:
        """
        Retrieve a single spectrum by scan number (indexed access).

        Args:
            scan_num: The scan number to retrieve.

        Returns:
            A Spectrum object, or None if the scan is not found.
        """
        scan_id = f'controllerType=0 controllerNumber=1 scan={scan_num}'
        try:
            spec = self._reader.get_by_id(scan_id)
        except (KeyError, IndexError):
            return None
        return _extract_spectrum(spec)

    def iter_spectra(self, ms_level: Optional[int] = None,
                     rt_range: Optional[Tuple[float, float]] = None
                     ) -> Generator[Spectrum, None, None]:
        """Iterate over spectra sequentially, optionally one MS level / RT window.

        Same signature as SpectrumCache.iter_spectra. The MS level is tested on the
        raw record, before the Spectrum is built; `rt_range` is (min, max) in minutes.
        """
        with mzml.MzML(self.path) as reader:
            for spec in reader:
                if ms_level is not None and spec.get('ms level', 0) != ms_level:
                    continue
                spectrum = _extract_spectrum(spec)
                if rt_range is not None and not (rt_range[0] <= spectrum.rt <= rt_range[1]):
                    continue
                yield spectrum

    def find_best_ms1(self, ms2_scan: int, precursor_mz: float,
                      n_ms1: int = 3, tol_da: float = 0.02) -> Optional[int]:
        """
        Find the MS1 scan with the strongest precursor peak.

        Searches backwards from *ms2_scan* through the preceding *n_ms1*
        MS1 scans and returns the one whose peak closest to *precursor_mz*
        has the highest intensity.

        Args:
            ms2_scan: Scan number of the MS2 spectrum.
            precursor_mz: Expected precursor m/z.
            n_ms1: Number of preceding MS1 scans to check (default 3).
            tol_da: Tolerance in Da for matching the precursor peak.

        Returns:
            Scan number of the best MS1, or the closest MS1 if the
            precursor is not detected in any of them.
        """
        ms1_scans: List[int] = []
        scan = ms2_scan - 1
        while len(ms1_scans) < n_ms1 and scan > 0:
            spec = self.get_spectrum(scan)
            if spec is not None and spec.ms_level == 1:
                ms1_scans.append(scan)
            scan -= 1

        best_scan = None
        best_int = 0.0
        for ms1_scan in ms1_scans:
            spec = self.get_spectrum(ms1_scan)
            if spec is None:
                continue
            mask = np.abs(spec.mz - precursor_mz) < tol_da
            if mask.any():
                max_int = float(spec.intensity[mask].max())
                if max_int > best_int:
                    best_int = max_int
                    best_scan = ms1_scan

        # Fallback to closest MS1 if precursor not found
        if best_scan is None and ms1_scans:
            best_scan = ms1_scans[0]
        return best_scan

    def recorded_precursor_ms1(self, scan_num: int, max_lookback: int = 500) -> Tuple[Optional[int], str]:
        """(MS1 scan, source) for an MSn scan: the scan its precursor element records.

        The recorded scan (``spectrumRef``) is used when it exists and is MS1; source
        ``'recorded'``. Otherwise the nearest earlier MS1 is returned with source
        ``'nearest_preceding:<reason>'`` (reason: ``no_recorded_ref``, ``recorded_ref_missing``,
        ``recorded_ref_not_ms1``), or ``(None, reason)``. Unlike ``find_best_ms1`` this does not
        look for the strongest precursor among neighbours: it is the scan the instrument chose.
        Same method on ``SpectrumCache``.
        """
        scan_id = f'controllerType=0 controllerNumber=1 scan={scan_num}'
        try:
            spec = self._reader.get_by_id(scan_id)
        except (KeyError, IndexError):
            return None, "scan_missing"
        precs = (spec.get("precursorList") or {}).get("precursor") or []
        ref = _scan_num_from_ref(precs[0].get("spectrumRef")) if precs else None
        if ref is None:
            reason = "no_recorded_ref"
        else:
            rs = self.get_spectrum(ref)
            if rs is not None and rs.ms_level == 1:
                return ref, "recorded"
            reason = "recorded_ref_missing" if rs is None else "recorded_ref_not_ms1"
        s = scan_num - 1
        while s > 0 and scan_num - s <= max_lookback:
            sp = self.get_spectrum(s)
            if sp is not None and sp.ms_level == 1:
                return s, f"nearest_preceding:{reason}"
            s -= 1
        return None, reason

    def extract_metadata(self, scan_num: int) -> Optional[Dict]:
        """
        Extract metadata for a single scan as a plain dict.

        Returns:
            Dict with keys: scan_num, ms_level, rt, filter_string,
            precursor_mz, precursor_charge, activation_type,
            isolation_window_target, isolation_window_lower,
            isolation_window_upper, isolation_width, ion_injection_time.
            None if the scan is not found.
        """
        spec = self.get_spectrum(scan_num)
        if spec is None:
            return None
        return {
            'scan_num': spec.scan_num,
            'ms_level': spec.ms_level,
            'rt': spec.rt,
            'filter_string': spec.filter_string,
            'precursor_mz': spec.precursor_mz,
            'precursor_charge': spec.precursor_charge,
            'activation_type': spec.activation_type,
            'isolation_window_target': spec.isolation_window_target,
            'isolation_window_lower': spec.isolation_window_lower,
            'isolation_window_upper': spec.isolation_window_upper,
            'isolation_width': spec.isolation_width,
            'ion_injection_time': spec.ion_injection_time,
        }
