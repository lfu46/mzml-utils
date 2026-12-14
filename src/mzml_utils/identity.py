"""Spectrum identity: is this the spectrum the search result names?

A search result names a spectrum by run, scan and charge. Everything said about it afterwards
(peptide, modification, site) is said about that spectrum, so a figure or a score built on another
one is wrong however good it looks. This module asks three questions before anything is drawn or
scored, and answers each ``pass``, ``fail`` or ``unverifiable``:

``file``
    The run named in the spectrum ID is the file the reader was built from. The names must be
    equal; a known conversion suffix (``_calibrated`` and its kin) is allowed, a shared prefix is
    not (``run_1`` is not ``run_10``). Where the scan carries its own title (msconvert writes
    ``<run>.<scan>.<scan>.<z> File:"<run>.raw"``), the title must name the same run and scan.
``precursor``
    The scan exists at MS level 2 or above, carries the result's charge, and its selected ion sits
    a whole number of isotope spacings from the result's observed m/z.
``pair``
    A dependent scan (the EThcD scan of an HCD-pd-EThcD method, say) was triggered from this
    scan. This is read from the instrument's own record, the Thermo trailer ``Master Scan
    Number``, which msconvert writes on every dependent scan as ``master scan number``. A scan
    with no such record is ``unverifiable``: the same isolation m/z a few scans later is where a
    pair is usually found, and is not evidence that it is one.

``unverifiable`` is never a pass. ``require_identity`` raises unless all three pass, so a caller
that plots only after it returns cannot plot the wrong spectrum silently.

Nothing here scores a match or changes a threshold of any search or validator. The only tolerance
is how far the selected ion may sit from a whole isotope spacing (``tol_ppm``).
"""
from __future__ import annotations

import os
from dataclasses import dataclass, field
from typing import Dict, Iterable, List, Optional, Sequence, Tuple

from .constants import NEUTRON_MASS
from .utils import parse_spectrum_id

PASS = "pass"
FAIL = "fail"
UNVERIFIABLE = "unverifiable"

# Suffixes a conversion or search step appends to a run's own name; find_mzml_file knows the same.
RUN_SUFFIXES: Tuple[str, ...] = ("_calibrated", "_mz_calibrated", "_ppm_calibrated", "_uncalibrated")
_SPECTRA_EXTENSIONS = (".mzml", ".mgf", ".raw", ".mzxml")
_MASTER_KEY = "master scan number"
_TITLE_KEY = "spectrum title"


@dataclass
class Check:
    """One answer: ``status`` is pass, fail or unverifiable; ``reason`` says why in words."""
    status: str
    reason: str = ""
    detail: Dict[str, object] = field(default_factory=dict)

    @property
    def passed(self) -> bool:
        return self.status == PASS


@dataclass
class IdentityReport:
    """The three answers for one spectrum ID. ``pairs`` is keyed by dependent scan number."""
    spectrum_id: str
    run: Optional[str]
    scan: Optional[int]
    file: Check
    precursor: Check
    pairs: Dict[int, Check] = field(default_factory=dict)

    @property
    def status(self) -> str:
        """fail if any answer fails, else unverifiable if any is, else pass."""
        states = [self.file.status, self.precursor.status] + [c.status for c in self.pairs.values()]
        if FAIL in states:
            return FAIL
        return UNVERIFIABLE if UNVERIFIABLE in states else PASS

    @property
    def ok(self) -> bool:
        return self.status == PASS

    def reasons(self) -> List[str]:
        """One line per answer that did not pass, each naming which question it belongs to."""
        out = []
        for name, chk in (("file", self.file), ("precursor", self.precursor)):
            if not chk.passed:
                out.append(f"{name} {chk.status}: {chk.reason}")
        for child, chk in sorted(self.pairs.items()):
            if not chk.passed:
                out.append(f"pair {chk.status} (scan {child}): {chk.reason}")
        return out

    def as_dict(self) -> Dict[str, object]:
        return {
            "spectrum_id": self.spectrum_id, "run": self.run, "scan": self.scan,
            "status": self.status,
            "file": self.file.status, "file_reason": self.file.reason,
            "precursor": self.precursor.status, "precursor_reason": self.precursor.reason,
            "pairs": {int(k): v.status for k, v in sorted(self.pairs.items())},
            "pair_reasons": {int(k): v.reason for k, v in sorted(self.pairs.items()) if v.reason},
            "isotope_offset": self.precursor.detail.get("isotope_offset"),
            "residual_ppm": self.precursor.detail.get("residual_ppm"),
        }


class IdentityError(RuntimeError):
    """The spectrum in hand is not shown to be the one the result names. ``report`` has the answers."""

    def __init__(self, report: IdentityReport):
        self.report = report
        super().__init__(f"{report.spectrum_id}: " + "; ".join(report.reasons()))


# --------------------------------------------------------------------------- #
# what the file itself records
# --------------------------------------------------------------------------- #
def _stem(path: str) -> str:
    base = os.path.basename(str(path).replace("\\", "/"))
    root, ext = os.path.splitext(base)
    return root if ext.lower() in _SPECTRA_EXTENSIONS else base


def source_name(reader) -> Optional[str]:
    """Name (no folder, no extension) of the spectra file a reader was built from, or None.

    A spectrum cache answers from the source it recorded when it was built, never from its own
    file name, so a cache that was renamed or copied under another run's name is still caught.
    """
    meta = getattr(reader, "meta", None)
    if callable(meta):
        try:
            src = (meta() or {}).get("source_mzml")
        except Exception:
            src = None
        return _stem(src) if src else None
    path = getattr(reader, "path", None)
    return _stem(path) if path else None


def scan_params(reader, scan_num: int) -> Optional[dict]:
    """The scan's remaining mzML parameters as a dict, or None when the reader keeps none.

    A spectrum cache keeps them per scan (``raw_meta``); an indexed mzML is asked directly.
    """
    raw_meta = getattr(reader, "raw_meta", None)
    if callable(raw_meta):
        try:
            return raw_meta(int(scan_num))
        except Exception:
            return None
    inner = getattr(reader, "_reader", None)
    if inner is not None and hasattr(inner, "get_by_id"):
        try:
            spec = inner.get_by_id(f"controllerType=0 controllerNumber=1 scan={int(scan_num)}")
        except Exception:
            return None
        return {k: v for k, v in spec.items() if k not in ("m/z array", "intensity array")}
    return None


def master_scan(reader, scan_num: int) -> Optional[int]:
    """The scan the instrument recorded as the trigger of ``scan_num``, or None when none is recorded."""
    params = scan_params(reader, scan_num)
    if not params:
        return None
    value = params.get(_MASTER_KEY)
    try:
        value = int(float(value))
    except (TypeError, ValueError):
        return None
    return value if value > 0 else None


def triggered_children(reader, scan_num: int, lookahead: int = 80) -> Tuple[List[int], bool]:
    """Scans the instrument recorded as triggered from ``scan_num``, and whether it keeps such records.

    Returns ``(children, record_seen)``. ``record_seen`` is True when any scan among the next
    ``lookahead`` carries a trigger record. Empty children with ``record_seen`` True means no
    dependent scan was acquired for this one; with ``record_seen`` False the file cannot say.
    """
    children: List[int] = []
    record_seen = False
    for s in range(int(scan_num) + 1, int(scan_num) + 1 + int(lookahead)):
        m = master_scan(reader, s)
        if m is None:
            continue
        record_seen = True
        if m == int(scan_num):
            children.append(s)
    return children, record_seen


# --------------------------------------------------------------------------- #
# the three questions
# --------------------------------------------------------------------------- #
def _same_run(named: str, actual: str) -> bool:
    return actual == named or any(actual == named + sfx for sfx in RUN_SUFFIXES)


def check_file(reader, spectrum_id: str) -> Check:
    """Is the run named in ``spectrum_id`` the file this reader was built from?"""
    run, scan, _ = parse_spectrum_id(str(spectrum_id))
    if run is None:
        return Check(FAIL, f"cannot read run and scan from {spectrum_id!r}")
    src = source_name(reader)
    detail: Dict[str, object] = {"named_run": run, "source": src}
    if src is not None and not _same_run(run, src):
        return Check(FAIL, f"the result names run {run!r}, the reader was built from {src!r}", detail)
    # The scan's own title, when the converter wrote one.
    params = scan_params(reader, scan) or {}
    title = str(params.get(_TITLE_KEY) or "").split(" ")[0]
    t_run, t_scan, _ = parse_spectrum_id(title) if title else (None, None, None)
    if t_run is not None:
        detail["title"] = title
        if not _same_run(t_run, run) and not _same_run(run, t_run):
            return Check(FAIL, f"scan {scan} carries the title of run {t_run!r}, not {run!r}", detail)
        if t_scan != scan:
            return Check(FAIL, f"scan {scan} carries the title of scan {t_scan}", detail)
    if src is None and t_run is None:
        return Check(UNVERIFIABLE, "the reader records neither its source file nor a scan title", detail)
    return Check(PASS, "", detail)


def check_precursor(reader, scan_num: int, charge: Optional[int] = None,
                    observed_mz: Optional[float] = None, tol_ppm: float = 10.0,
                    max_isotope_offset: int = 4) -> Check:
    """Is ``scan_num`` a fragment scan of the precursor the result reports?

    The selected ion may sit up to ``max_isotope_offset`` isotope spacings from the result's
    observed m/z (searches report another isotope peak than the instrument picked), and within
    ``tol_ppm`` of that whole spacing.
    """
    sp = reader.get_spectrum(int(scan_num))
    if sp is None:
        return Check(FAIL, f"scan {scan_num} is not in the file")
    detail: Dict[str, object] = {"ms_level": sp.ms_level, "scan_charge": sp.precursor_charge,
                                 "selected_mz": sp.precursor_mz}
    if sp.ms_level < 2:
        return Check(FAIL, f"scan {scan_num} is an MS{sp.ms_level} scan, not a fragment scan", detail)
    compared = 0
    scan_z = int(sp.precursor_charge or 0)
    if charge and scan_z:
        compared += 1
        if int(charge) != scan_z:
            return Check(FAIL, f"the result reports charge {int(charge)}, scan {scan_num} was "
                               f"selected at charge {scan_z}", detail)
    z = scan_z or int(charge or 0)
    selected = float(sp.precursor_mz or 0.0)
    if observed_mz and selected and z:
        compared += 1
        spacing = NEUTRON_MASS / z
        j = int(round((selected - float(observed_mz)) / spacing))
        residual_ppm = abs(selected - (float(observed_mz) + j * spacing)) / float(observed_mz) * 1e6
        detail.update(isotope_offset=j, residual_ppm=round(residual_ppm, 3))
        if abs(j) > max_isotope_offset or residual_ppm > tol_ppm:
            return Check(FAIL, f"scan {scan_num} selected m/z {selected:.4f}, the result reports "
                               f"{float(observed_mz):.4f} (not a whole isotope spacing apart)", detail)
    if not compared:
        return Check(UNVERIFIABLE, f"neither charge nor m/z could be compared for scan {scan_num}", detail)
    return Check(PASS, "", detail)


def check_pair(reader, parent_scan: int, child_scan: int, iso_tol: float = 0.002,
               child_activations: Optional[Iterable[str]] = None) -> Check:
    """Was ``child_scan`` triggered from ``parent_scan``, by the instrument's own record?

    ``child_activations`` (``("EThcD", "ETD")``, say) also requires the dependent scan to be of
    one of those activation types.
    """
    child = reader.get_spectrum(int(child_scan))
    parent = reader.get_spectrum(int(parent_scan))
    if child is None or parent is None:
        missing = child_scan if child is None else parent_scan
        return Check(FAIL, f"scan {missing} is not in the file")
    same_iso = abs(float(child.isolation_window_target or child.precursor_mz or 0.0)
                   - float(parent.isolation_window_target or parent.precursor_mz or 0.0)) <= iso_tol
    same_z = int(child.precursor_charge or 0) == int(parent.precursor_charge or 0)
    detail: Dict[str, object] = {"same_isolation_target": same_iso, "same_charge": same_z,
                                 "scan_gap": int(child_scan) - int(parent_scan),
                                 "child_activation": child.activation_type}
    if child_activations is not None and child.activation_type not in set(child_activations):
        return Check(FAIL, f"scan {child_scan} is {child.activation_type or 'of unknown activation'}, "
                           f"not one of {sorted(set(child_activations))}", detail)
    master = master_scan(reader, int(child_scan))
    detail["master_scan"] = master
    if master is None:
        # No record to ask. Two scans isolated at different m/z or charge are still not a pair,
        # whatever is missing: without this, an override for "unverifiable" let a scan of another
        # precursor be drawn as the result's (found on real data, 2026-12-13).
        if not (same_iso and same_z):
            return Check(FAIL, f"scan {child_scan} carries no trigger record and was isolated at "
                               f"another m/z or charge than scan {parent_scan}: not its dependent "
                               f"scan", detail)
        return Check(UNVERIFIABLE, f"scan {child_scan} carries no trigger record; the pair would rest "
                                   f"on precursor m/z and scan order alone", detail)
    if master != int(parent_scan):
        return Check(FAIL, f"scan {child_scan} was triggered from scan {master}, not from "
                           f"scan {parent_scan}", detail)
    if not (same_iso and same_z):
        return Check(FAIL, f"scan {child_scan} names scan {parent_scan} as its trigger but was "
                           f"isolated at another m/z or charge", detail)
    return Check(PASS, "", detail)


def check_identity(reader, spectrum_id: str, observed_mz: Optional[float] = None,
                   charge: Optional[int] = None, child_scans: Sequence[int] = (),
                   tol_ppm: float = 10.0, max_isotope_offset: int = 4,
                   child_activations: Optional[Iterable[str]] = None) -> IdentityReport:
    """All three answers for one search result.

    ``charge`` defaults to the charge in the spectrum ID. ``child_scans`` are the dependent scans
    a caller intends to use with this one; with none given, no pair is asked about.
    """
    run, scan, id_charge = parse_spectrum_id(str(spectrum_id))
    file_chk = check_file(reader, spectrum_id)
    if scan is None:
        return IdentityReport(str(spectrum_id), run, scan, file_chk,
                              Check(FAIL, f"cannot read a scan number from {spectrum_id!r}"))
    prec_chk = check_precursor(reader, scan, charge if charge else id_charge, observed_mz,
                               tol_ppm=tol_ppm, max_isotope_offset=max_isotope_offset)
    pairs = {int(c): check_pair(reader, scan, int(c), child_activations=child_activations)
             for c in child_scans}
    return IdentityReport(str(spectrum_id), run, scan, file_chk, prec_chk, pairs)


def require_identity(reader, spectrum_id: str, **kwargs) -> IdentityReport:
    """``check_identity``, raising :class:`IdentityError` unless every answer is a pass."""
    report = check_identity(reader, spectrum_id, **kwargs)
    if not report.ok:
        raise IdentityError(report)
    return report
