"""MGF peak lists behind the same reader interface as ``MzMLReader`` / ``SpectrumCache``.

``open_spectra(path)`` returns an :class:`MGFReader` for ``.mgf`` files, so code that reads mzML
reads a deposited peak list unchanged: ``get_spectrum(scan)``, ``iter_spectra()``, ``with ... as r``.

An MGF carries less than an mzML, and the gaps are explicit rather than guessed:

* ``ms_level`` is ``2`` for every block (MGF has no level field); ``activation_type`` is ``""``.
* The scan number comes from ``SCANS=`` when it is an integer, else from the title: TPP/DTA style
  ``<run>.<scan>.<scan>.<z>[.<n>].dta`` or ``scan=<n>``. A block with none of these gets no scan
  number and is reachable only by title.
* ``rt`` is ``RTINSECONDS`` / 60 (minutes, as mzML scan start time is read).

The file is indexed once by byte offset (title lines only; peaks are parsed on demand), so a
several-hundred-MB deposit opens in seconds. A title that occurs more than once must carry identical
peaks: :meth:`MGFReader.get_by_title` raises ``ValueError`` otherwise. Several titles can map to one
scan (the same spectrum written once per assumed charge); :meth:`get_spectrum` then returns the first
and :meth:`titles_for_scan` lists them all.
"""
from __future__ import annotations

import re
from typing import Dict, Generator, List, Optional

import numpy as np

from .reader import Spectrum

_TPP = re.compile(r"\.(\d+)\.(\d+)\.(\d+)(?:\.\d+)?(?:\.dta)?$")
_SCANEQ = re.compile(r"scan=(\d+)")


def scan_from_title(title: str, scans_field: str = "") -> Optional[int]:
    """Scan number from an integer ``SCANS=`` value or a TPP/DTA-style or ``scan=N`` title."""
    s = (scans_field or "").strip()
    if s.isdigit():
        return int(s)
    for text in (s, title or ""):
        m = _TPP.search(text)
        if m and m.group(1) == m.group(2):
            return int(m.group(1))
        m = _SCANEQ.search(text)
        if m:
            return int(m.group(1))
    return None


class MGFReader:
    """Indexed, read-only access to one MGF file. Use through ``open_spectra(path)``."""

    def __init__(self, path: str):
        self.path = str(path)
        self._fh = open(self.path, "rb")
        self._by_title: Dict[str, List[int]] = {}
        self._by_scan: Dict[int, List[str]] = {}
        self._order: List[str] = []
        self._index()

    # -- index ------------------------------------------------------------------------------
    def _index(self) -> None:
        fh = self._fh
        fh.seek(0)
        start, title, scans = None, None, ""
        while True:
            pos = fh.tell()
            line = fh.readline()
            if not line:
                break
            if line.startswith(b"BEGIN IONS"):
                start, title, scans = pos, None, ""
            elif start is not None and line.startswith(b"TITLE="):
                title = line[6:].decode("utf-8", "replace").strip()
            elif start is not None and line.startswith(b"SCANS="):
                scans = line[6:].decode("utf-8", "replace").strip()
            elif line.startswith(b"END IONS") and start is not None:
                key = title if title is not None else f"#offset{start}"
                if key not in self._by_title:
                    self._by_title[key] = []
                    self._order.append(key)
                    sn = scan_from_title(title or "", scans)
                    if sn is not None:
                        self._by_scan.setdefault(sn, []).append(key)
                self._by_title[key].append(start)
                start = None

    # -- parsing ----------------------------------------------------------------------------
    def _parse(self, offset: int, key: str) -> Spectrum:
        fh = self._fh
        fh.seek(offset)
        params: Dict[str, str] = {}
        mz, it = [], []
        for raw in fh:
            line = raw.decode("utf-8", "replace").strip()
            if not line or line.startswith("BEGIN IONS") or line[0] in "#;!/":
                continue
            if line.startswith("END IONS"):
                break
            if "=" in line and not line[0].isdigit():
                k, v = line.split("=", 1)
                params[k.upper()] = v.strip()
                continue
            parts = line.split()
            mz.append(float(parts[0]))
            it.append(float(parts[1]) if len(parts) > 1 else 0.0)
        mz_a, it_a = np.asarray(mz, float), np.asarray(it, float)
        o = np.argsort(mz_a, kind="stable")
        mz_a, it_a = mz_a[o], it_a[o]
        pep = params.get("PEPMASS", "0").split()
        z = re.match(r"(\d+)", params.get("CHARGE", "") or "")
        rt = params.get("RTINSECONDS")
        sn = scan_from_title(params.get("TITLE", ""), params.get("SCANS", ""))
        return Spectrum(
            scan_num=sn if sn is not None else 0, mz=mz_a, intensity=it_a, ms_level=2,
            rt=float(rt) / 60.0 if rt else 0.0,
            precursor_mz=float(pep[0]) if pep else 0.0,
            precursor_intensity=float(pep[1]) if len(pep) > 1 else 0.0,
            precursor_charge=int(z.group(1)) if z else 0,
            tic=float(it_a.sum()) if len(it_a) else 0.0,
            base_peak_mz=float(mz_a[np.argmax(it_a)]) if len(it_a) else 0.0,
            base_peak_intensity=float(it_a.max()) if len(it_a) else 0.0,
        )

    # -- public interface -------------------------------------------------------------------
    @property
    def titles(self) -> List[str]:
        return list(self._order)

    def titles_for_scan(self, scan_num: int) -> List[str]:
        return list(self._by_scan.get(int(scan_num), []))

    def get_by_title(self, title: str) -> Optional[Spectrum]:
        offs = self._by_title.get(title)
        if not offs:
            return None
        first = self._parse(offs[0], title)
        for off in offs[1:]:
            other = self._parse(off, title)
            if not (np.array_equal(first.mz, other.mz) and np.array_equal(first.intensity, other.intensity)):
                raise ValueError(f"{self.path}: title {title!r} occurs {len(offs)} times with different peaks")
        return first

    def get_spectrum(self, scan_num: int) -> Optional[Spectrum]:
        keys = self._by_scan.get(int(scan_num))
        return self.get_by_title(keys[0]) if keys else None

    def iter_spectra(self, ms_level: Optional[int] = None,
                     **_ignored) -> Generator[Spectrum, None, None]:
        if ms_level not in (None, 2):
            return
        for key in self._order:
            yield self._parse(self._by_title[key][0], key)

    def close(self) -> None:
        if self._fh and not self._fh.closed:
            self._fh.close()

    def __enter__(self):
        return self

    def __exit__(self, *args):
        self.close()

    def __len__(self) -> int:
        return len(self._order)
