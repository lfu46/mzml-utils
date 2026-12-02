"""Tests for mzml_utils.topdown: glycoproteoform masses, disulfide-aware fragments, isotope-envelope
matching with its decoy control, hydrogen-shifted mixtures, overlap handling, profile helpers."""
import json
import subprocess
import types
from pathlib import Path

import numpy as np
import pytest
from pyteomics import mass

from mzml_utils import FragmentCalculator
from mzml_utils import topdown as td
from mzml_utils.constants import PROTON

SEQ = "ACDEFGHIKCLMNK"          # Cys at 2 and 10, Asn at 13


# ---- glycans -----------------------------------------------------------------------------------

@pytest.mark.parametrize("text", ["HexNAc2Hex5", "Man5GlcNAc2", "N2H5", "Hex5 HexNAc2", "HexNAc(2)Hex(5)"])
def test_parse_glycan_spellings(text):
    assert td.parse_glycan(text) == {"HexNAc": 2, "Hex": 5}
    assert td.glycan_name(text) == "HexNAc2Hex5"


@pytest.mark.parametrize("bad", ["", "Hex5Xyz2", "five hexoses", {"Xyz": 1}, {"Hex": -1}])
def test_parse_glycan_never_guesses(bad):
    with pytest.raises(ValueError):
        td.parse_glycan(bad)


def test_glycan_mass_is_residue_mass():
    comp = td.glycan_composition("HexNAc2Hex5")
    assert mass.calculate_mass(composition=comp) == pytest.approx(2 * 203.079373 + 5 * 162.052824, abs=1e-4)


def test_glycan_remnants_n_glycan_rule():
    rem = td.glycan_remnants("HexNAc2Hex5")
    names = {td.glycan_name(r) for r in rem}
    assert {"", "HexNAc1", "HexNAc2", "HexNAc2Hex1", "HexNAc2Hex5"} <= names
    assert "Hex1" not in names and "HexNAc1Hex1" not in names      # a hexose needs the two core HexNAc
    assert len(rem) == 3 + 5                                         # 0, 1, 2 HexNAc; then 1..5 Hex on two
    assert len(td.glycan_remnants("HexNAc2Hex5", n_glycan=False)) == 3 * 6


# ---- proteoform ----------------------------------------------------------------------------------

def test_proteoform_masses():
    bare = td.Proteoform(SEQ)
    assert bare.mass() == pytest.approx(mass.calculate_mass(sequence=SEQ), abs=1e-6)
    bonded = td.Proteoform(SEQ, [(2, 10)])
    assert bare.mass() - bonded.mass() == pytest.approx(2 * 1.00782503, abs=1e-6)
    assert bonded.mass(disulfides="reduced") == pytest.approx(bare.mass(), abs=1e-9)
    glyco = bonded.with_glycan(13, "N2H5")
    assert glyco.mass() - bonded.mass() == pytest.approx(2 * 203.079373 + 5 * 162.052824, abs=1e-4)
    assert glyco.mass(average=True) > glyco.mass()
    assert glyco.with_glycan(13, {}).glycans == {}


@pytest.mark.parametrize("kwargs", [dict(disulfides=[(1, 10)]), dict(disulfides=[(2, 10), (2, 10)]),
                                    dict(glycans={99: "N2H5"})])
def test_proteoform_rejects_impossible(kwargs):
    with pytest.raises(ValueError):
        td.Proteoform(SEQ, **kwargs)


# ---- fragments ----------------------------------------------------------------------------------

def test_fragments_agree_with_fragment_calculator():
    calc = FragmentCalculator(SEQ, [], precursor_charge=3, max_fragment_charge=2)
    theirs = {}
    for kind, ions in (("b", calc.calculate_b_ions()), ("y", calc.calculate_y_ions()),
                       ("c", calc.calculate_c_ions()), ("z", calc.calculate_z_ions())):
        for ion in ions:
            if not ion.neutral_loss:
                theirs[(kind, ion.ion_number, ion.charge)] = ion.mz
    ours = td.terminal_fragments(td.Proteoform(SEQ), ion_types=("b", "y", "c", "z"))
    compared = 0
    for f in ours:
        for z in (1, 2):
            key = (f.ion_type, f.number, z)
            if key in theirs:
                # z ions: this module counts the electron of the radical; 0.00055 / z apart
                assert f.mz(z) == pytest.approx(theirs[key], abs=1e-3)
                compared += 1
    assert compared >= 4 * (len(SEQ) - 1)


def test_disulfide_decides_which_fragments_are_released():
    pf = td.Proteoform(SEQ, [(2, 10)], {13: "N2H5"})
    released = {f.label.split("+")[0] for f in td.terminal_fragments(pf)}
    assert released == {"b1", "b10", "b11", "b12", "b13", "y1", "y2", "y3", "y4", "y13"}
    every = td.terminal_fragments(pf, include_unreleased=True)
    held = [f for f in every if not f.released]
    assert len(every) == 2 * (len(SEQ) - 1) and len(held) == 16
    assert all(f.held_by == ((2, 10),) for f in held)       # a tuple of bonds: several can hold one fragment
    opened = td.terminal_fragments(pf, disulfides="reduced")
    assert len(opened) == 2 * (len(SEQ) - 1) and all(f.released for f in opened)


def test_glycan_follows_the_site_and_ladder_adds_remnants():
    pf = td.Proteoform(SEQ, [], {13: "N2H5"})
    full = {f.label: f for f in td.terminal_fragments(pf)}
    assert "b12" in full and "b13+HexNAc2Hex5" in full and "y2+HexNAc2Hex5" in full and "y1" in full
    assert full["b13+HexNAc2Hex5"].has_glycosite and not full["b12"].has_glycosite
    ladder = [f for f in td.terminal_fragments(pf, remnants="ladder") if f.ion_type == "b" and f.number == 13]
    assert len(ladder) == len(td.glycan_remnants("N2H5"))
    assert sum(f.full_glycan for f in ladder) == 1
    none = [f for f in td.terminal_fragments(pf, remnants="none") if f.number == 13 and f.ion_type == "b"]
    assert len(none) == 1 and none[0].glycan == ""


def test_intact_species_and_losses():
    pf = td.Proteoform(SEQ, [(2, 10)], {13: "N2H5"})
    labels = [s.label for s in td.intact_species(pf, remnants="full", losses=("H2O",))]
    assert labels == ["M+HexNAc2Hex5", "M+HexNAc2Hex5-H2O"]
    a, b = td.intact_species(pf, remnants="full", losses=("H2O",))
    assert a.mono_mass - b.mono_mass == pytest.approx(18.010565, abs=1e-5)
    assert a.mono_mass == pytest.approx(pf.mass(), abs=1e-6)
    with pytest.raises(ValueError):
        td.intact_species(pf, losses=("CO2",))


def test_glycoform_masses_and_assignment_keep_every_candidate():
    pf = td.Proteoform(SEQ, [(2, 10)])
    cands = td.glycoform_masses(pf, ["N2H5", "N2H6", "N4H5"], site=13, average=True)
    assert set(cands) == {"HexNAc2Hex5", "HexNAc2Hex6", "HexNAc4Hex5"}
    obs = cands["HexNAc2Hex5"] + 0.3
    res = td.assign_masses([obs, 1.0], {**cands, "twin": cands["HexNAc2Hex5"] + 0.5}, tol_da=1.0)
    assert [h["name"] for h in res[0]["candidates"]] == ["twin", "HexNAc2Hex5"]
    assert res[1]["candidates"] == []
    with pytest.raises(ValueError):
        td.assign_masses([obs], cands)


# ---- envelope matching ---------------------------------------------------------------------------

def _spectrum(parts, noise=40, seed=7, resolve=0.01):
    """Centroids for (fragment, charge, height, hydrogen shift) parts plus random low peaks.

    Peaks closer than ``resolve`` m/z become one centroid at their intensity-weighted mean, as
    on an instrument: a 13C peak and a +H peak are 4.5 mDa apart and are not resolved.
    """
    rng = np.random.default_rng(seed)
    mz, inten = [], []
    for frag, z, height, shift in parts:
        iso_mass, iso_ab = td.fragment_envelope(frag.composition, min_rel=0.01)
        mz.extend((iso_mass + shift * 1.00782503 + z * PROTON) / z)
        inten.extend(height * iso_ab / iso_ab.max())
    mz.extend(rng.uniform(300, 2000, noise))
    inten.extend(rng.uniform(1, 5, noise))
    order = np.argsort(mz)
    mz, inten = np.array(mz)[order], np.array(inten)[order]
    out_mz, out_int = [], []
    start = 0
    for i in range(1, len(mz) + 1):
        if i == len(mz) or mz[i] - mz[i - 1] > resolve:
            w = inten[start:i]
            out_mz.append(float((mz[start:i] * w).sum() / w.sum()))
            out_int.append(float(w.sum()))
            start = i
    return np.array(out_mz), np.array(out_int)


BIG = td.Proteoform("ARKCSLTGKWTNDLGSNMTIGAVNSRGEFTGTYITAVTATSNEIKESPLHG", [], {17: "N2H5"})


def test_match_finds_the_planted_fragment_and_the_control_finds_nothing():
    frags = td.terminal_fragments(BIG, ion_types=("b", "y"))
    target = next(f for f in frags if f.label == "b30+HexNAc2Hex5")
    mz, inten = _spectrum([(target, 3, 1000.0, 0)])
    matches = td.match_fragments(frags, mz, inten, max_charge=5, tol_ppm=5)
    assert [(m.fragment.label, m.charge) for m in matches] == [("b30+HexNAc2Hex5", 3)]
    assert matches[0].cosine > 0.99 and abs(matches[0].error_ppm) < 0.5
    control = td.decoy_match_counts(frags, mz, inten, max_charge=5, tol_ppm=5)
    assert control["target"] == 1 and control["decoy_mean"] == 0.0
    assert control["false_match_rate"] == 0.0
    assert td.match_fragments(frags, mz, inten, max_charge=5, tol_ppm=5, mass_shift=7.33) == []
    assert td.match_fragments(frags, np.array([]), np.array([])) == []


def test_hydrogen_mixture_is_fitted():
    frags = td.terminal_fragments(BIG, ion_types=("z",))
    target = next(f for f in frags if f.number == 12)
    mz, inten = _spectrum([(target, 1, 300.0, 0), (target, 1, 700.0, 1)])
    kw = dict(charges=lambda f: (1,), tol_ppm=5, min_cosine=0.97)
    assert not [m for m in td.match_fragments([target], mz, inten, **kw)]
    mixed = td.match_fragments([target], mz, inten, hydrogen_shifts=(0, 1), **kw)
    assert len(mixed) == 1
    assert mixed[0].hydrogen_weights == pytest.approx((0.3, 0.7), abs=0.03)
    assert mixed[0].main_hydrogen_shift == 1
    with pytest.raises(ValueError):
        td.match_fragments([target], mz, inten, hydrogen_shifts=())


def test_overlapping_candidates_are_named_and_apportioned():
    species = td.intact_species(BIG, remnants="full", losses=("NH3",))
    real, loss = species
    # a look-alike 0.984 Da above the ammonia-loss form: same peaks, shifted by one isotope
    twin = td.TopDownFragment("M", 0, 1, len(BIG), loss.composition + mass.Composition({"O": 1, "N": -1, "H": -1}),
                              loss.mono_mass + 0.984016, glycan="twin")
    mz, inten = _spectrum([(loss, 4, 1000.0, 0)], noise=0)
    matches = td.match_fragments([loss, twin], mz, inten, charges=lambda f: (4,), tol_ppm=5, min_cosine=0.5)
    assert len(matches) == 2                                   # both pass on their own
    shares = dict(zip((m.fragment.glycan for m in matches),
                      td.apportion_overlaps(matches, mz, inten, tol_ppm=5)))
    assert shares["HexNAc2Hex5-NH3"] > 0.95 and shares["twin"] < 0.05
    alone = td.match_fragments([real], *_spectrum([(real, 4, 1000.0, 0)], noise=0), charges=lambda f: (4,))
    assert td.apportion_overlaps(alone, mz, inten) == [1.0]
    same = td.match_fragments([loss, td.TopDownFragment("b", 7, 1, 7, loss.composition, loss.mono_mass)],
                              mz, inten, charges=lambda f: (4,), tol_ppm=5)
    named = td.shared_explanations(same)
    assert all(len(others) == 1 for _, others in named)


# ---- profile helpers ---------------------------------------------------------------------------

def _profile(centers, heights, lo=990.0, hi=1010.0, step=0.002, width=0.01):
    mz = np.arange(lo, hi, step)
    y = sum(h * np.exp(-0.5 * ((mz - c) / width) ** 2) for c, h in zip(centers, heights)) + 1.0
    return mz, y


def test_centroid_and_average_profile():
    mz, y = _profile([1000.0003, 1004.5011], [500.0, 80.0])
    mzc, ic, noise = td.centroid_profile(mz, y, snr=3.0)
    assert mzc == pytest.approx([1000.0003, 1004.5011], abs=2e-4)
    assert ic[0] > ic[1] and (noise > 0).all()
    assert all(len(a) == 0 for a in td.centroid_profile(mz[:2], y[:2]))
    scans = [types.SimpleNamespace(mz=mz, intensity=y), types.SimpleNamespace(mz=mz[::2], intensity=3 * y[::2])]
    grid, mean = td.average_profile(scans)
    assert len(grid) == len(mz) and mean[len(mz) // 2] == pytest.approx(2 * y[len(mz) // 2], rel=1e-3)
    with pytest.raises(ValueError):
        td.average_profile([])


def test_charge_overlay_puts_charges_on_one_mass_axis():
    m = 15000.0
    mz5, y5 = _profile([m / 5 + PROTON], [100.0], lo=2990, hi=3010)
    mz6, y6 = _profile([m / 6 + PROTON], [60.0], lo=2490, hi=2510)
    mz = np.concatenate([mz6, mz5])
    y = np.concatenate([y6, y5]) - 1.0
    mass_axis, summed, per = td.charge_overlay(mz, y, charges=(5, 6), mass_range=(14990.0, 15010.0), step=0.01)
    assert mass_axis[np.argmax(summed)] == pytest.approx(m, abs=0.02)
    assert set(per) == {5, 6} and summed.max() == pytest.approx(160.0, rel=0.02)
    with pytest.raises(ValueError):
        td.charge_overlay(mz, y, charges=(5, 6), mass_range=(10000.0, 20000.0))


# ---- UniDec (optional) ---------------------------------------------------------------------------

def test_unidec_missing_environment_says_how_to_make_it(monkeypatch, tmp_path):
    monkeypatch.setenv("MZML_UTILS_UNIDEC_PYTHON", str(tmp_path / "no-such-python"))
    with pytest.raises(FileNotFoundError, match="venv"):
        td.unidec_python()


def test_unidec_relative_work_folder_is_made_absolute(monkeypatch, tmp_path):
    """UniDec is started inside the work folder. With a relative folder every path of the job was
    relative as well and was read against the folder itself, so the folder was doubled (the bug of
    the first real run). No UniDec is needed here: the call is captured."""
    seen = {}

    def fake_run(cmd, cwd=None, **kwargs):
        seen["cmd"], seen["cwd"] = [Path(c) for c in cmd[1:]], Path(cwd)
        job = json.loads(Path(cmd[2]).read_text())
        seen["job"] = job
        np.save(job["mass_out"], np.array([[15000.0, 1.0], [15001.0, 2.0]]))
        Path(job["peaks_out"]).write_text(json.dumps({"peaks": [{"mass": 15001.0, "height": 2.0}],
                                                      "unidec_version": "test"}))
        return types.SimpleNamespace(returncode=0, stdout="", stderr="")

    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(td, "unidec_python", lambda: Path("python-with-unidec"))
    monkeypatch.setattr(td.subprocess, "run", fake_run)
    mz = np.linspace(2000.0, 2100.0, 50)
    res = td.unidec_deconvolve(mz, np.ones(50), "relative/work", mz_range=(1500, 4200),
                               charge_range=(3, 10), mass_range=(14000, 17000))
    work = (tmp_path / "relative" / "work").resolve()
    assert seen["cwd"] == work and seen["cwd"].is_absolute()
    assert all(c.is_absolute() and c.parent == work for c in seen["cmd"])
    for key in ("input", "mass_out", "peaks_out"):
        assert Path(seen["job"][key]).is_absolute() and Path(seen["job"][key]).parent == work
    assert not (work / "relative").exists()
    assert res["peaks"][0]["mass"] == 15001.0 and res["unidec_version"] == "test"


def _unidec_engine_starts() -> bool:
    try:
        python = td.unidec_python()
    except FileNotFoundError:
        return False
    probe = ("import os, subprocess, unidec; exe = os.path.join(os.path.dirname(unidec.__file__), 'bin', "
             "'unidecmac' if os.uname().sysname == 'Darwin' else 'unideclinux'); "
             "r = subprocess.run([exe], capture_output=True, text=True, timeout=30); "
             "raise SystemExit(1 if 'dyld' in r.stderr or 'Library not loaded' in r.stderr or r.returncode < 0 else 0)")
    try:
        return subprocess.run([str(python), "-c", probe], capture_output=True, timeout=120).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        return False


@pytest.mark.skipif(not _unidec_engine_starts(), reason="no UniDec environment with a starting engine here")
def test_unidec_end_to_end_on_a_synthetic_protein(monkeypatch, tmp_path):
    """The real engine, from a relative work folder: two species 162 Da apart at charges 6 to 8 come
    back at their masses. Runs only where UniDec is installed and its engine starts."""
    grid = np.arange(1800.0, 2800.0, 0.02)
    y = np.zeros_like(grid)
    for m, height in ((15000.0, 100.0), (15162.0, 50.0)):
        for z in (6, 7, 8):
            y += height * np.exp(-0.5 * ((grid - (m + z * PROTON) / z) / 0.25) ** 2)
    monkeypatch.chdir(tmp_path)
    res = td.unidec_deconvolve(grid, y, "unidec_run", mz_range=(1800, 2800), charge_range=(4, 10),
                               mass_range=(14000, 16000), mass_bin=1.0, peak_window=20.0, peak_threshold=0.05)
    masses = sorted(p["mass"] for p in res["peaks"])
    assert any(abs(m - 15000.0) <= 3.0 for m in masses) and any(abs(m - 15162.0) <= 3.0 for m in masses)
    top = max(res["peaks"], key=lambda p: p["height"])
    assert abs(top["mass"] - 15000.0) <= 3.0
    assert len(res["mass"]) == len(res["intensity"]) > 100 and res["config"]["massbins"] == 1.0
