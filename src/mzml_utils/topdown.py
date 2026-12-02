"""Top-down glycoprotein primitives.

Intact and fragment-level calculations for a glycosylated protein chain:

- ``Proteoform``: a sequence with its disulfide bonds and glycans, and its elemental
  composition and mass (monoisotopic or average).
- ``parse_glycan`` / ``glycan_name`` / ``glycan_remnants``: glycan compositions and the ladder
  of partial glycans a collision can leave on the protein.
- ``glycoform_masses`` / ``assign_masses``: intact-mass glycoform assignment that returns EVERY
  candidate inside the tolerance, never a silent single choice.
- ``terminal_fragments`` / ``intact_species``: backbone fragments that respect the disulfide
  topology, with the glycan (full, partial ladder or none) on fragments that hold a glycosite.
- ``centroid_profile`` / ``match_fragments`` / ``decoy_match_counts``: isotope-envelope matching
  of multiply charged fragments against a spectrum, with a mass-shift control.
- ``average_profile``: averaging of profile scans on the instrument's own sampling.
- ``unidec_deconvolve``: charge deconvolution by UniDec, run in its own Python environment.

Why the disulfide matters. A backbone cleavage between the two cysteines of an intact disulfide
does not separate the chain: both pieces stay linked and no terminal fragment is released. A
glycosite inside such a loop therefore never appears on an ordinary b or y ion, however good the
spectrum. ``terminal_fragments(..., disulfides="intact")`` marks those fragments ``released=False``.

Masses come from elemental compositions (pyteomics), so the same object gives the monoisotopic
mass, the average mass and the exact isotope envelope. The b/y/c/z conventions are the ones of
``mzml_utils.fragments.FragmentCalculator`` and are pinned against it in ``tests/test_topdown.py``.

Composition is not structure: a glycan here is a count of residues. A remnant ladder is a list of
masses consistent with an N-glycan core, not a statement about which bonds broke.
"""
from __future__ import annotations

import itertools
import json
import os
import re
import subprocess
import textwrap
from dataclasses import dataclass, field
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Mapping, Optional, Sequence, Tuple, Union

import numpy as np
from pyteomics import mass as _mass

from .constants import PROTON
from .isotopes import isotope_distribution

__all__ = [
    "GLYCAN_RESIDUES", "parse_glycan", "glycan_name", "glycan_composition", "glycan_remnants",
    "Proteoform", "TopDownFragment", "terminal_fragments", "intact_species",
    "glycoform_masses", "assign_masses",
    "average_profile", "centroid_profile",
    "EnvelopeMatch", "fragment_envelope", "match_fragments", "decoy_match_counts",
    "shared_explanations", "apportion_overlaps", "NEUTRAL_LOSSES", "charge_overlay",
    "unidec_python", "unidec_deconvolve",
]

# --------------------------------------------------------------------------------------------
# Glycans
# --------------------------------------------------------------------------------------------

#: Elemental composition of each glycan residue as it sits in a glycan (monosaccharide minus water).
GLYCAN_RESIDUES: Dict[str, Dict[str, int]] = {
    "HexNAc": {"C": 8, "H": 13, "N": 1, "O": 5},
    "Hex": {"C": 6, "H": 10, "O": 5},
    "Fuc": {"C": 6, "H": 10, "O": 4},
    "NeuAc": {"C": 11, "H": 17, "N": 1, "O": 8},
    "NeuGc": {"C": 11, "H": 17, "N": 1, "O": 9},
    "Phospho": {"H": 1, "O": 3, "P": 1},
    "Sulfo": {"O": 3, "S": 1},
}
_ORDER = tuple(GLYCAN_RESIDUES)

# Names accepted by parse_glycan. The single letters are the lab's short notation
# (N = HexNAc, H = Hex, F = Fuc, A = NeuAc, G = NeuGc).
_ALIASES = {
    "HexNAc": "HexNAc", "GlcNAc": "HexNAc", "GalNAc": "HexNAc", "N": "HexNAc",
    "Hex": "Hex", "Man": "Hex", "Gal": "Hex", "Glc": "Hex", "H": "Hex",
    "Fuc": "Fuc", "dHex": "Fuc", "F": "Fuc",
    "NeuAc": "NeuAc", "Neu5Ac": "NeuAc", "Sia": "NeuAc", "A": "NeuAc",
    "NeuGc": "NeuGc", "Neu5Gc": "NeuGc", "G": "NeuGc",
    "Phospho": "Phospho", "Sulfo": "Sulfo",
}
_TOKEN = re.compile("(" + "|".join(sorted(map(re.escape, _ALIASES), key=len, reverse=True))
                    + r")\(?(\d+)\)?")
_SUBSCRIPTS = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")

GlycanLike = Union[str, Mapping[str, int]]


def parse_glycan(text: GlycanLike) -> Dict[str, int]:
    """Glycan composition from text such as ``HexNAc2Hex5``, ``Man5GlcNAc2`` or ``N2H5``.

    A mapping is validated and returned as a plain dict. Residues with a zero count are dropped.
    Raises ``ValueError`` on anything it cannot read in full; it never guesses.
    """
    if not isinstance(text, str):
        out = {}
        for key, count in text.items():
            if key not in GLYCAN_RESIDUES:
                raise ValueError(f"Unknown glycan residue '{key}'; known: {', '.join(_ORDER)}")
            if int(count) < 0:
                raise ValueError(f"Negative count for '{key}'")
            if int(count):
                out[key] = int(count)
        return out
    cleaned = re.sub(r"[\s\-_]", "", text.translate(_SUBSCRIPTS))
    out: Dict[str, int] = {}
    pos = 0
    for m in _TOKEN.finditer(cleaned):
        if m.start() != pos:
            break
        residue = _ALIASES[m.group(1)]
        out[residue] = out.get(residue, 0) + int(m.group(2))
        pos = m.end()
    if pos != len(cleaned) or not cleaned:
        raise ValueError(f"Cannot read glycan composition '{text}'")
    return {k: v for k, v in out.items() if v}


def glycan_name(composition: GlycanLike) -> str:
    """Canonical name, residues in a fixed order: ``HexNAc2Hex5``. Empty string for no glycan."""
    comp = parse_glycan(composition)
    return "".join(f"{k}{comp[k]}" for k in _ORDER if comp.get(k))


def glycan_composition(composition: GlycanLike) -> _mass.Composition:
    """Elemental composition a glycan adds to the protein it is attached to."""
    total = _mass.Composition()
    for residue, count in parse_glycan(composition).items():
        total += _mass.Composition(GLYCAN_RESIDUES[residue]) * count
    return total


def glycan_remnants(composition: GlycanLike, n_glycan: bool = True) -> List[Dict[str, int]]:
    """Every partial glycan a full glycan can leave behind, the empty and the full one included.

    With ``n_glycan=True`` the list is limited to masses consistent with an N-glycan core: any
    hexose needs two HexNAc, and fucose needs one HexNAc; sialic acid, phosphate and sulfate
    need a hexose. This is a ladder of MASSES. It says nothing about which bonds broke.
    """
    full = parse_glycan(composition)
    keys = [k for k in _ORDER if full.get(k)]
    out = []
    for counts in itertools.product(*(range(full[k] + 1) for k in keys)):
        comp = {k: c for k, c in zip(keys, counts) if c}
        if n_glycan:
            hexnac, hexose = comp.get("HexNAc", 0), comp.get("Hex", 0)
            others = sum(v for k, v in comp.items() if k not in ("HexNAc", "Hex", "Fuc"))
            if hexose and hexnac < 2:
                continue
            if comp.get("Fuc", 0) and hexnac < 1:
                continue
            if others and not hexose:
                continue
        out.append(comp)
    return out


# --------------------------------------------------------------------------------------------
# Proteoform
# --------------------------------------------------------------------------------------------

_WATER = _mass.Composition({"H": 2, "O": 1})


def _residues(sequence: str) -> _mass.Composition:
    """Composition of a run of residues with no terminal water."""
    return _mass.Composition(sequence=sequence) - _WATER


def _mass_of(composition: Mapping[str, int], average: bool = False) -> float:
    return float(_mass.calculate_mass(composition=composition, average=average))


@dataclass(frozen=True)
class Proteoform:
    """One protein chain with its disulfide bonds and glycans. Positions are 1-based."""

    sequence: str
    disulfides: Tuple[Tuple[int, int], ...] = ()
    glycans: Mapping[int, Mapping[str, int]] = field(default_factory=dict)

    def __post_init__(self):
        seq = self.sequence.upper()
        bonds = tuple(sorted((min(a, b), max(a, b)) for a, b in self.disulfides))
        used = [p for bond in bonds for p in bond]
        if len(set(used)) != len(used):
            raise ValueError("A cysteine appears in more than one disulfide")
        for p in used:
            if not 1 <= p <= len(seq) or seq[p - 1] != "C":
                raise ValueError(f"Disulfide position {p} is not a cysteine of the sequence")
        glycans = {}
        for site, comp in dict(self.glycans).items():
            if not 1 <= int(site) <= len(seq):
                raise ValueError(f"Glycosite {site} is outside the sequence")
            glycans[int(site)] = parse_glycan(comp)
        object.__setattr__(self, "sequence", seq)
        object.__setattr__(self, "disulfides", bonds)
        object.__setattr__(self, "glycans", glycans)

    def __len__(self) -> int:
        return len(self.sequence)

    def with_glycan(self, site: int, composition: GlycanLike) -> "Proteoform":
        """A copy with the glycan at ``site`` replaced (an empty composition removes it)."""
        glycans = {k: v for k, v in self.glycans.items() if k != site}
        comp = parse_glycan(composition)
        if comp:
            glycans[site] = comp
        return Proteoform(self.sequence, self.disulfides, glycans)

    def composition(self, glycans: bool = True, disulfides: str = "intact") -> _mass.Composition:
        """Elemental composition of the neutral chain.

        ``disulfides="intact"`` removes two hydrogens per bond; ``"reduced"`` leaves free thiols.
        """
        if disulfides not in ("intact", "reduced"):
            raise ValueError("disulfides must be 'intact' or 'reduced'")
        comp = _mass.Composition(sequence=self.sequence)
        if disulfides == "intact":
            comp -= _mass.Composition({"H": 2}) * len(self.disulfides)
        if glycans:
            for g in self.glycans.values():
                comp += glycan_composition(g)
        return comp

    def mass(self, average: bool = False, glycans: bool = True, disulfides: str = "intact") -> float:
        """Neutral mass: monoisotopic by default, abundance-weighted average with ``average=True``."""
        return _mass_of(self.composition(glycans=glycans, disulfides=disulfides), average)


# --------------------------------------------------------------------------------------------
# Intact level: glycoform masses and assignment
# --------------------------------------------------------------------------------------------

#: Mass a sodium adds when it replaces a proton (monoisotopic, average).
_SODIUM = (21.981944, 21.98183)


def glycoform_masses(proteoform: Proteoform, glycans: Iterable[GlycanLike], site: int,
                     average: bool = True, sodium: int = 0,
                     disulfides: str = "intact") -> Dict[str, float]:
    """Neutral mass of the chain carrying each glycan at ``site``.

    Keys are canonical glycan names, with ``+Na``, ``+2Na`` ... variants up to ``sodium``.
    """
    out: Dict[str, float] = {}
    for g in glycans:
        name = glycan_name(g) or "no glycan"
        base = proteoform.with_glycan(site, g).mass(average=average, disulfides=disulfides)
        for n in range(sodium + 1):
            label = name if not n else f"{name}+{'' if n == 1 else n}Na"
            out[label] = base + n * _SODIUM[1 if average else 0]
    return out


def assign_masses(observed: Iterable[float], candidates: Mapping[str, float],
                  tol_da: Optional[float] = None, tol_ppm: Optional[float] = None) -> List[dict]:
    """Every candidate within tolerance of each observed mass, nearest first.

    One of ``tol_da`` / ``tol_ppm`` is required. A mass with no candidate is returned with an
    empty ``candidates`` list; one with several keeps them all, so an ambiguity stays visible.
    """
    if (tol_da is None) == (tol_ppm is None):
        raise ValueError("Give exactly one of tol_da or tol_ppm")
    rows = []
    for obs in observed:
        tol = tol_da if tol_da is not None else obs * tol_ppm * 1e-6
        hits = [{"name": name, "mass": m, "error_da": obs - m, "error_ppm": (obs - m) / m * 1e6}
                for name, m in candidates.items() if abs(obs - m) <= tol]
        hits.sort(key=lambda h: abs(h["error_da"]))
        rows.append({"observed": float(obs), "candidates": hits})
    return rows


# --------------------------------------------------------------------------------------------
# Fragments
# --------------------------------------------------------------------------------------------

# What each ion type adds to the bare run of residues, as a NEUTRAL composition; the charge is
# carried by protons. Same conventions as constants.ION_ADJUSTMENTS (z is the z+1 ETD product).
_ION_DELTA: Dict[str, Dict[str, int]] = {
    "a": {"C": -1, "O": -1},
    "b": {},
    "c": {"N": 1, "H": 3},
    "y": {"H": 2, "O": 1},
    "z": {"O": 1, "N": -1},
}
_N_TERMINAL = ("a", "b", "c")


@dataclass(frozen=True)
class TopDownFragment:
    """One theoretical species: a terminal fragment, or the whole chain (``ion_type='M'``)."""

    ion_type: str
    number: int
    start: int
    end: int
    composition: Mapping[str, int]
    mono_mass: float
    glycan: str = ""
    glycan_site: Optional[int] = None
    full_glycan: bool = False
    released: bool = True
    held_by: Tuple[Tuple[int, int], ...] = ()

    @property
    def label(self) -> str:
        base = "M" if self.ion_type == "M" else f"{self.ion_type}{self.number}"
        if not self.glycan:
            return base
        return f"{base}{self.glycan}" if self.glycan.startswith("-") else f"{base}+{self.glycan}"

    @property
    def has_glycosite(self) -> bool:
        return self.glycan_site is not None

    def mz(self, charge: int) -> float:
        return (self.mono_mass + charge * PROTON) / charge

    def average_mass(self) -> float:
        return _mass_of(self.composition, average=True)


def _glycan_options(proteoform: Proteoform, start: int, end: int, remnants: str,
                    n_glycan: bool) -> List[Tuple[_mass.Composition, str, Optional[int], bool]]:
    """Glycan states of the stretch start..end: (composition, name, site, is_full)."""
    sites = [s for s in sorted(proteoform.glycans) if start <= s <= end]
    if not sites:
        return [(_mass.Composition(), "", None, False)]
    per_site = []
    for s in sites:
        full = proteoform.glycans[s]
        if remnants == "full":
            options = [full]
        elif remnants == "none":
            options = [{}]
        elif remnants == "ladder":
            options = glycan_remnants(full, n_glycan=n_glycan)
        else:
            raise ValueError("remnants must be 'full', 'ladder' or 'none'")
        per_site.append([(s, o, o == full) for o in options])
    out = []
    for combo in itertools.product(*per_site):
        comp = _mass.Composition()
        for _, o, _ in combo:
            comp += glycan_composition(o)
        name = "+".join(glycan_name(o) for _, o, _ in combo if o)
        out.append((comp, name, sites[0], all(f for _, _, f in combo)))
    return out


def terminal_fragments(proteoform: Proteoform, ion_types: Sequence[str] = ("b", "y"),
                       disulfides: str = "intact", remnants: str = "full",
                       n_glycan: bool = True,
                       include_unreleased: bool = False) -> List[TopDownFragment]:
    """Terminal backbone fragments of a proteoform.

    Parameters
    ----------
    ion_types : any of ``a b c y z``.
    disulfides : ``"intact"`` (default) or ``"reduced"``.
        Intact: a cleavage between the two cysteines of a bond releases nothing, and a fragment
        that holds a whole bond is two hydrogens lighter. Reduced: every cleavage releases its
        fragments and all cysteines are free thiols.
    remnants : glycan state of a fragment that holds a glycosite.
        ``"full"`` the whole glycan, ``"ladder"`` every partial glycan from ``glycan_remnants``
        (the unglycosylated form included), ``"none"`` no glycan.
    include_unreleased : also return the fragments an intact disulfide holds back, marked
        ``released=False`` with the bonds responsible in ``held_by``. Use it to draw the map.
    """
    if disulfides not in ("intact", "reduced"):
        raise ValueError("disulfides must be 'intact' or 'reduced'")
    for t in ion_types:
        if t not in _ION_DELTA:
            raise ValueError(f"Unknown ion type '{t}'; known: {', '.join(_ION_DELTA)}")
    seq, length = proteoform.sequence, len(proteoform)
    bonds = proteoform.disulfides if disulfides == "intact" else ()
    out: List[TopDownFragment] = []
    for i in range(1, length):                      # cleavage between residue i and i + 1
        crossing = tuple(b for b in bonds if b[0] <= i < b[1])
        if crossing and not include_unreleased:
            continue
        for t in ion_types:
            start, end = (1, i) if t in _N_TERMINAL else (i + 1, length)
            base = _residues(seq[start - 1:end]) + _mass.Composition(_ION_DELTA[t])
            inside = sum(1 for a, b in bonds if start <= a and b <= end)
            base -= _mass.Composition({"H": 2}) * inside
            number = i if t in _N_TERMINAL else length - i
            for gcomp, gname, gsite, is_full in _glycan_options(proteoform, start, end,
                                                                remnants, n_glycan):
                comp = base + gcomp
                out.append(TopDownFragment(t, number, start, end, comp, _mass_of(comp),
                                           glycan=gname, glycan_site=gsite, full_glycan=is_full,
                                           released=not crossing, held_by=crossing))
    return out


#: Small neutral losses of an intact chain, as elemental compositions.
NEUTRAL_LOSSES: Dict[str, Dict[str, int]] = {"H2O": {"H": 2, "O": 1}, "NH3": {"N": 1, "H": 3}}


def intact_species(proteoform: Proteoform, remnants: str = "ladder", n_glycan: bool = True,
                   disulfides: str = "intact",
                   losses: Sequence[str] = ()) -> List[TopDownFragment]:
    """The whole chain with each glycan state: the protein-level analogue of a Y-ion ladder.

    A collision often strips the glycan before it breaks the backbone, so the chain with one or
    two HexNAc left is direct evidence that the glycan was on this chain.

    ``losses`` adds the chain minus each named neutral loss (keys of ``NEUTRAL_LOSSES``), labelled
    ``M+glycan-H2O``. Pass them when large fragments are searched: the glycan masses form a dense
    lattice, and a chain that lost water can weigh the same as a large fragment with a different
    glycan (see ``shared_explanations``).
    """
    length = len(proteoform)
    base = proteoform.composition(glycans=False, disulfides=disulfides)
    out = []
    for gcomp, gname, gsite, is_full in _glycan_options(proteoform, 1, length, remnants, n_glycan):
        comp = base + gcomp
        out.append(TopDownFragment("M", 0, 1, length, comp, _mass_of(comp), glycan=gname,
                                   glycan_site=gsite, full_glycan=is_full))
        for loss in losses:
            if loss not in NEUTRAL_LOSSES:
                raise ValueError(f"Unknown loss '{loss}'; known: {', '.join(NEUTRAL_LOSSES)}")
            lcomp = comp - _mass.Composition(NEUTRAL_LOSSES[loss])
            out.append(TopDownFragment("M", 0, 1, length, lcomp, _mass_of(lcomp),
                                       glycan=f"{gname}-{loss}" if gname else f"-{loss}",
                                       glycan_site=gsite, full_glycan=False))
    return out


# --------------------------------------------------------------------------------------------
# Spectra: averaging and centroiding of profile data
# --------------------------------------------------------------------------------------------

def average_profile(spectra: Iterable, grid: Optional[np.ndarray] = None
                    ) -> Tuple[np.ndarray, np.ndarray]:
    """Average PROFILE scans by interpolating each onto one m/z axis.

    The axis defaults to the sampling of the scan with the most points, so the instrument's own
    point spacing is kept (it widens with m/z; a fixed bin leaves holes at high m/z or
    under-samples at low m/z). ``average_spectra`` bins centroids and suits centroided data.
    ``spectra`` yields objects with ``.mz`` and ``.intensity``.
    """
    scans = [(np.asarray(s.mz, float), np.asarray(s.intensity, float)) for s in spectra]
    scans = [(m, i) for m, i in scans if len(m) > 1]
    if not scans:
        raise ValueError("No scans with data to average")
    if grid is None:
        grid = max(scans, key=lambda s: len(s[0]))[0]
    total = np.zeros(len(grid))
    for m, i in scans:
        total += np.interp(grid, m, i, left=0.0, right=0.0)
    return np.asarray(grid, float), total / len(scans)


def centroid_profile(mz: np.ndarray, intensity: np.ndarray, snr: float = 3.0,
                     chunk: int = 2000) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Centroids of a profile spectrum: local maxima above ``snr`` times the local noise.

    The noise is the median of the non-zero points in each run of ``chunk`` points. Peak m/z is
    refined by a parabola through the three points around the maximum. Returns ``(mz,
    intensity, noise_at_peak)``.
    """
    mz = np.asarray(mz, float)
    y = np.asarray(intensity, float)
    if len(mz) < 3:
        return np.array([]), np.array([]), np.array([])
    noise = np.empty(len(y))
    for a in range(0, len(y), chunk):
        seg = y[a:a + chunk]
        nz = seg[seg > 0]
        noise[a:a + chunk] = np.median(nz) if len(nz) else 0.0
    idx = np.flatnonzero((y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:])) + 1
    idx = idx[y[idx] >= snr * np.maximum(noise[idx], 1e-12)]
    y0, y1, y2 = y[idx - 1], y[idx], y[idx + 1]
    denom = y0 - 2 * y1 + y2
    with np.errstate(divide="ignore", invalid="ignore"):
        offset = np.where(denom != 0, 0.5 * (y0 - y2) / denom, 0.0)
    offset = np.clip(offset, -0.5, 0.5)
    step = np.where(offset >= 0, mz[idx + 1] - mz[idx], mz[idx] - mz[idx - 1])
    return mz[idx] + offset * step, y1, noise[idx]


def charge_overlay(mz: np.ndarray, intensity: np.ndarray, charges: Iterable[int],
                   mass_range: Tuple[float, float], step: float = 0.05
                   ) -> Tuple[np.ndarray, np.ndarray, Dict[int, np.ndarray]]:
    """Zero-charge spectrum by putting each charge state on the mass axis and adding them.

    For each charge ``z`` the m/z window that corresponds to ``mass_range`` is read as
    ``mass = z * (m/z - proton)`` and interpolated onto one mass axis. This is NOT a
    deconvolution: it assumes the windows of the listed charges do not overlap each other or any
    other species, which holds when the charge states are assigned and well separated (check
    with ``match_fragments`` first). Returns ``(mass, summed, per_charge)``.
    """
    mz = np.asarray(mz, float)
    intensity = np.asarray(intensity, float)
    mass = np.arange(mass_range[0], mass_range[1] + step / 2, step)
    per_charge: Dict[int, np.ndarray] = {}
    windows = []
    for z in charges:
        lo, hi = mass_range[0] / z + PROTON, mass_range[1] / z + PROTON
        for other_z, other_lo, other_hi in windows:
            if lo < other_hi and other_lo < hi:
                raise ValueError(f"The m/z windows of charges {other_z} and {z} overlap for this "
                                 "mass range; an overlay is not valid here")
        windows.append((z, lo, hi))
        per_charge[z] = np.interp(mass / z + PROTON, mz, intensity, left=0.0, right=0.0)
    return mass, np.sum(list(per_charge.values()), axis=0), per_charge


# --------------------------------------------------------------------------------------------
# Isotope-envelope matching
# --------------------------------------------------------------------------------------------

@dataclass(frozen=True)
class EnvelopeMatch:
    """One fragment matched at one charge state."""

    fragment: TopDownFragment
    charge: int
    cosine: float
    n_matched: int
    n_expected: int
    intensity: float
    error_ppm: float
    top_mz: float
    hydrogen_shifts: Tuple[int, ...] = (0,)
    hydrogen_weights: Tuple[float, ...] = (1.0,)

    @property
    def label(self) -> str:
        return f"{self.fragment.label} {self.charge}+"

    @property
    def main_hydrogen_shift(self) -> int:
        """The hydrogen shift that carries most of the fitted signal (0 when none was fitted)."""
        return self.hydrogen_shifts[int(np.argmax(self.hydrogen_weights))]


_ENVELOPE_CACHE: Dict[Tuple, Tuple[np.ndarray, np.ndarray]] = {}


def fragment_envelope(composition: Mapping[str, int], min_rel: float = 0.15
                      ) -> Tuple[np.ndarray, np.ndarray]:
    """Neutral isotope masses and abundances of a composition, peaks below ``min_rel`` of the
    tallest dropped. Abundances are scaled so the tallest is 1."""
    key = (tuple(sorted((k, int(v)) for k, v in composition.items() if v)), min_rel)
    if key not in _ENVELOPE_CACHE:
        mono = _mass_of(composition)
        dist = isotope_distribution({k: v for k, v in composition.items() if v},
                                    n_peaks=int(8 + mono / 600.0))
        keep = dist.abundance >= min_rel * dist.abundance.max()
        _ENVELOPE_CACHE[key] = (dist.mass[keep], dist.abundance[keep] / dist.abundance.max())
    return _ENVELOPE_CACHE[key]


_HYDROGEN = 1.00782503


def _lookup(theo_mz: np.ndarray, mz: np.ndarray, inten: np.ndarray, tol_ppm: float):
    """Nearest centroid to each theoretical m/z: (intensity or 0, ppm error, hit mask)."""
    pos = np.searchsorted(mz, theo_mz)
    left = np.clip(pos - 1, 0, len(mz) - 1)
    right = np.clip(pos, 0, len(mz) - 1)
    pick = np.where(np.abs(mz[left] - theo_mz) <= np.abs(mz[right] - theo_mz), left, right)
    err = (mz[pick] - theo_mz) / theo_mz * 1e6
    hit = np.abs(err) <= tol_ppm
    return np.where(hit, inten[pick], 0.0), err, hit


def _nonneg_fit(design: np.ndarray, obs: np.ndarray) -> np.ndarray:
    """Non-negative least squares for a handful of columns, by trying every active set."""
    n = design.shape[1]
    best, best_res = np.zeros(n), float(obs @ obs)
    for r in range(1, n + 1):
        for cols in itertools.combinations(range(n), r):
            sub = design[:, cols]
            w, *_ = np.linalg.lstsq(sub, obs, rcond=None)
            if (w < 0).any():
                continue
            res = float(((sub @ w - obs) ** 2).sum())
            if res < best_res - 1e-12:
                best, best_res = np.zeros(n), res
                best[list(cols)] = w
    return best


def match_fragments(fragments: Iterable[TopDownFragment], mz: np.ndarray, intensity: np.ndarray,
                    max_charge: int = 12, tol_ppm: float = 10.0, min_cosine: float = 0.8,
                    min_isotopes: int = 3, mz_range: Optional[Tuple[float, float]] = None,
                    mass_shift: float = 0.0,
                    charges: Optional[Callable[[TopDownFragment], Iterable[int]]] = None,
                    hydrogen_shifts: Sequence[int] = (0,)) -> List[EnvelopeMatch]:
    """Match the isotope envelope of each fragment, at each plausible charge, to centroids.

    A match needs the tallest isotope of the model present, at least ``min_isotopes`` isotopes
    within ``tol_ppm`` (or all of them when the envelope has fewer), and a cosine of observed
    against modelled abundances of at least ``min_cosine``. Every passing (fragment, charge)
    pair is returned: two candidates that explain the same peaks are both listed, and
    ``shared_explanations`` finds them.

    ``hydrogen_shifts`` models species that differ by whole hydrogens and overlap in one
    envelope, as electron-based dissociation gives: ``(0, 1)`` for z-dot with z-dot+H,
    ``(-1, 0)`` for c-dot with c or a cysteine radical with its thiol. The envelope is then
    fitted as a non-negative mix of the shifted copies and the weights come back on the match.
    More copies fit noise more easily; the decoy control runs the same fit, so compare with it.

    ``mass_shift`` moves every theoretical mass by that many Da, for the decoy control in
    ``decoy_match_counts``. ``charges`` overrides the default 1..``max_charge``.
    """
    mz = np.asarray(mz, float)
    intensity = np.asarray(intensity, float)
    order = np.argsort(mz)
    mz, intensity = mz[order], intensity[order]
    if not len(mz):
        return []
    shifts = tuple(int(k) for k in hydrogen_shifts)
    if not shifts:
        raise ValueError("hydrogen_shifts needs at least one entry")
    lo, hi = mz_range if mz_range else (mz[0], mz[-1])
    out: List[EnvelopeMatch] = []
    for frag in fragments:
        iso_mass, iso_ab = fragment_envelope(frag.composition)
        need = min(min_isotopes, len(iso_mass))
        k_min, k_max = min(shifts), max(shifts)
        slots = len(iso_mass) + (k_max - k_min)
        design = np.zeros((slots, len(shifts)))
        slot_mass = np.zeros(slots)
        slot_weight = np.zeros(slots)
        for c, k in enumerate(shifts):          # one hydrogen ~ one isotope slot
            rows = np.arange(len(iso_mass)) + (k - k_min)
            design[rows, c] = iso_ab
            slot_mass[rows] += (iso_mass + k * _HYDROGEN) * iso_ab
            slot_weight[rows] += iso_ab
        slot_mass = slot_mass / np.maximum(slot_weight, 1e-12) + mass_shift
        for z in (charges(frag) if charges else range(1, max_charge + 1)):
            theo = (slot_mass + z * PROTON) / z
            if theo[0] < lo or theo[-1] > hi:
                continue
            obs, err, hit = _lookup(theo, mz, intensity, tol_ppm)
            if hit.sum() < need:
                continue
            weights = _nonneg_fit(design, obs) if len(shifts) > 1 else np.array([1.0])
            model = design @ weights
            if not model.any():
                continue
            top = int(np.argmax(model))
            expected = model >= 0.15 * model.max()
            if not hit[top] or (hit & expected).sum() < min(need, int(expected.sum())):
                continue
            cosine = float(obs @ model / (np.linalg.norm(obs) * np.linalg.norm(model)))
            if cosine < min_cosine:
                continue
            total = float(weights.sum())
            out.append(EnvelopeMatch(frag, z, cosine, int((hit & expected).sum()),
                                     int(expected.sum()), float(obs[expected].sum()),
                                     float(np.average(err[hit], weights=obs[hit])),
                                     float(theo[top]), shifts,
                                     tuple(float(w / total) for w in weights)))
    return out


def shared_explanations(matches: Sequence[EnvelopeMatch], tol_ppm: float = 10.0
                        ) -> List[Tuple[EnvelopeMatch, List[str]]]:
    """For each match, the labels of the OTHER matches that sit on the same peaks.

    Two matches share an explanation when they have the same charge and their tallest
    isotopes lie within ``tol_ppm``. A fragment whose list is not empty is not uniquely
    identified. Put the competitors (for example ``intact_species`` with losses) into the same
    ``matches`` list before calling this.
    """
    by_charge: Dict[int, List[EnvelopeMatch]] = {}
    for m in matches:
        by_charge.setdefault(m.charge, []).append(m)
    out = []
    for m in matches:
        others = [o.fragment.label for o in by_charge[m.charge]
                  if o is not m and abs(o.top_mz - m.top_mz) / m.top_mz * 1e6 <= tol_ppm
                  and o.fragment.label != m.fragment.label]
        out.append((m, sorted(set(others))))
    return out


def _model_peaks(match: "EnvelopeMatch") -> Tuple[np.ndarray, np.ndarray]:
    """Theoretical m/z and abundance of every isotope peak of a match, hydrogen mix included."""
    iso_mass, iso_ab = fragment_envelope(match.fragment.composition)
    mzs, abund = [], []
    for k, w in zip(match.hydrogen_shifts, match.hydrogen_weights):
        if w > 0:
            mzs.append((iso_mass + k * _HYDROGEN + match.charge * PROTON) / match.charge)
            abund.append(iso_ab * w)
    return np.concatenate(mzs), np.concatenate(abund)


def apportion_overlaps(matches: Sequence[EnvelopeMatch], mz: np.ndarray, intensity: np.ndarray,
                       tol_ppm: float = 10.0, max_group: int = 8) -> List[float]:
    """Share of the signal each match keeps when overlapping matches are fitted TOGETHER.

    Glycan masses form a dense lattice: four HexNAc weigh 2.05 Da more than five hexoses, and a
    chain that lost water weighs the same as a large fragment with another glycan. The envelope
    of a 16 kDa species is some fifteen isotopes wide, so a candidate 2 Da away still scores a
    high cosine on its neighbour's peaks. This function groups matches of one charge whose
    envelopes overlap in m/z, fits the observed peaks as a non-negative mix of all of them, and
    returns each match's share of the fitted signal (1.0 for a match with no neighbour). A share
    near zero means the peaks are explained without that candidate. It does not prove the
    candidate absent: a minor species under a major one is below what this can see.
    """
    mz = np.asarray(mz, float)
    intensity = np.asarray(intensity, float)
    order_mz = np.argsort(mz)
    mz, intensity = mz[order_mz], intensity[order_mz]
    models = [_model_peaks(m) for m in matches]
    shares = [1.0] * len(matches)
    order = sorted(range(len(matches)), key=lambda i: (matches[i].charge, models[i][0].min()))
    groups: List[List[int]] = []
    for i in order:
        lo, hi = models[i][0].min(), models[i][0].max()
        if groups and matches[groups[-1][0]].charge == matches[i].charge and lo <= groups[-1][-1]:
            groups[-1][-1] = max(groups[-1][-1], hi)
            groups[-1].insert(-1, i)
        else:
            groups.append([i, hi])
    for group in groups:
        members = group[:-1]
        if len(members) < 2:
            continue
        if len(members) > max_group:        # keep the best-scoring; the rest get no share
            members = sorted(members, key=lambda i: -matches[i].cosine)
            for i in members[max_group:]:
                shares[i] = 0.0
            members = members[:max_group]
        all_mz = np.sort(np.concatenate([models[i][0] for i in members]))
        centers = [all_mz[0]]
        for value in all_mz[1:]:
            if (value - centers[-1]) / value * 1e6 > tol_ppm:
                centers.append(value)
        centers = np.array(centers)
        design = np.zeros((len(centers), len(members)))
        for col, i in enumerate(members):
            slot = np.clip(np.searchsorted(centers, models[i][0] * (1 + tol_ppm * 1e-6)) - 1,
                           0, len(centers) - 1)
            np.add.at(design[:, col], slot, models[i][1])
        obs, _, _ = _lookup(centers, mz, intensity, tol_ppm)
        weights = _nonneg_fit(design, obs)
        contrib = design.sum(axis=0) * weights
        total = contrib.sum()
        for col, i in enumerate(members):
            shares[i] = float(contrib[col] / total) if total > 0 else 0.0
    return shares


#: Mass shifts for the decoy control. Non-integer, and away from common losses and adducts
#: (water, ammonia, sodium, oxidation), so a shifted envelope cannot land on a real relative.
DECOY_SHIFTS = (-13.47, -11.61, -7.33, -5.29, 5.29, 7.33, 11.61, 13.47)


def decoy_match_counts(fragments: Sequence[TopDownFragment], mz: np.ndarray,
                       intensity: np.ndarray, shifts: Sequence[float] = DECOY_SHIFTS,
                       **match_kwargs) -> Dict[str, object]:
    """Target matches against the same search with every mass shifted.

    Returns ``{"target": n, "decoy": {shift: n}, "decoy_mean": x, "false_match_rate": x / n}``.
    The rate is an estimate of how many target matches chance alone would give under the same
    thresholds; it is ``nan`` when there is no target match.
    """
    target = len(match_fragments(fragments, mz, intensity, **match_kwargs))
    decoy = {s: len(match_fragments(fragments, mz, intensity, mass_shift=s, **match_kwargs))
             for s in shifts}
    mean = float(np.mean(list(decoy.values()))) if decoy else float("nan")
    return {"target": target, "decoy": decoy, "decoy_mean": mean,
            "false_match_rate": mean / target if target else float("nan")}


# --------------------------------------------------------------------------------------------
# UniDec (optional, in its own environment)
# --------------------------------------------------------------------------------------------

_UNIDEC_RUNNER = textwrap.dedent("""
    import json, sys
    import numpy as np
    from unidec import engine
    job = json.load(open(sys.argv[1]))
    eng = engine.UniDec()
    eng.open_file(job["input"])
    for key, value in job["config"].items():
        if not hasattr(eng.config, key):
            raise SystemExit(f"UniDec config has no setting '{key}'")
        setattr(eng.config, key, value)
    eng.process_data()
    eng.run_unidec(silent=True)
    eng.pick_peaks()
    np.save(job["mass_out"], np.asarray(eng.data.massdat))
    peaks = [{"mass": float(p.mass), "height": float(p.height),
              "area": float(getattr(p, "area", 0) or 0),
              "dscore": float(getattr(p, "dscore", 0) or 0)} for p in eng.pks.peaks]
    import unidec
    from importlib.metadata import version
    json.dump({"peaks": peaks, "unidec_version": version("unidec")}, open(job["peaks_out"], "w"))
""")


def unidec_python() -> Path:
    """The Python that has UniDec. ``MZML_UTILS_UNIDEC_PYTHON`` overrides ``~/.venvs/unidec``.

    UniDec 9 needs numpy 2, so it lives in its own environment and is called as a subprocess.
    """
    candidate = Path(os.environ.get("MZML_UTILS_UNIDEC_PYTHON",
                                    Path.home() / ".venvs" / "unidec" / "bin" / "python"))
    if not candidate.exists():
        raise FileNotFoundError(
            f"UniDec environment not found at {candidate}. Create it with "
            "`python3 -m venv ~/.venvs/unidec && ~/.venvs/unidec/bin/pip install unidec`, "
            "or point MZML_UTILS_UNIDEC_PYTHON at a Python that has UniDec.")
    return candidate


def unidec_deconvolve(mz: np.ndarray, intensity: np.ndarray, work_dir: Union[str, Path],
                      mz_range: Tuple[float, float], charge_range: Tuple[int, int],
                      mass_range: Tuple[float, float], mass_bin: float = 1.0,
                      peak_window: float = 10.0, peak_threshold: float = 0.02,
                      config: Optional[Mapping[str, object]] = None,
                      timeout: int = 600) -> Dict[str, object]:
    """Charge-deconvolute one spectrum with UniDec.

    STATUS: run end to end with UniDec 9.0.2 on macOS (2026-12-02): a native avidin monomer
    spectrum gave the main glycoform masses that isotope-envelope matching had assigned, and a
    synthetic two-species spectrum is the test (it runs only where UniDec is installed). The
    settings are passed by UniDec's own names. On macOS the pip wheel's engine is linked against
    the Homebrew hdf5, fftw and libomp of the machine it was built on, in those versions; where
    Homebrew has others, the engine does not start and UniDec hands back an empty spectrum, which
    is reported below as an error. Either install those versions, or give the engine private
    copies beside it with its load paths rewritten, which leaves Homebrew alone. Not run on
    Linux or Windows. Nothing else in this module depends on UniDec.

    Writes the spectrum and the job into ``work_dir``, runs UniDec in its own environment, and
    returns ``{"mass", "intensity", "peaks", "config", "unidec_version"}``. ``config`` passes
    further UniDec settings by their own names and wins over the arguments here. The settings
    actually used come back in ``config`` so a result can be reproduced.
    """
    work = Path(work_dir).resolve()      # UniDec runs inside it; a relative path would double
    work.mkdir(parents=True, exist_ok=True)
    keep = (np.asarray(mz) >= mz_range[0]) & (np.asarray(mz) <= mz_range[1])
    spectrum = work / "unidec_input.txt"
    np.savetxt(spectrum, np.column_stack([np.asarray(mz)[keep], np.asarray(intensity)[keep]]),
               fmt="%.5f %.4f")
    settings: Dict[str, object] = {
        "minmz": float(mz_range[0]), "maxmz": float(mz_range[1]),
        "startz": int(charge_range[0]), "endz": int(charge_range[1]),
        "masslb": float(mass_range[0]), "massub": float(mass_range[1]),
        "massbins": float(mass_bin), "peakwindow": float(peak_window),
        "peakthresh": float(peak_threshold),
    }
    settings.update(dict(config or {}))
    job = {"input": str(spectrum), "config": settings,
           "mass_out": str(work / "unidec_mass.npy"), "peaks_out": str(work / "unidec_peaks.json")}
    (work / "unidec_job.json").write_text(json.dumps(job, indent=2))
    (work / "unidec_runner.py").write_text(_UNIDEC_RUNNER)
    run = subprocess.run([str(unidec_python()), str(work / "unidec_runner.py"),
                          str(work / "unidec_job.json")], cwd=work, capture_output=True,
                         text=True, timeout=timeout)
    if run.returncode != 0:
        raise RuntimeError(f"UniDec failed ({run.returncode}):\n{run.stderr[-2000:]}")
    massdat = np.load(job["mass_out"])
    if massdat.ndim != 2 or not len(massdat):
        tail = (run.stdout + run.stderr)[-1500:]
        raise RuntimeError(
            "UniDec returned no mass spectrum: its compiled engine did not run. On macOS the "
            "engine links against Homebrew hdf5, fftw and libomp in the versions it was built "
            "with; check with `otool -L <unidec>/bin/unidecmac`, then install those versions or "
            "place private copies beside the engine and point it at them with "
            "`install_name_tool`. Output tail:\n" + tail)
    result = json.loads(Path(job["peaks_out"]).read_text())
    return {"mass": massdat[:, 0], "intensity": massdat[:, 1], "peaks": result["peaks"],
            "config": settings, "unidec_version": result["unidec_version"]}
