# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added
- **`mzml_utils.identity`: is this the spectrum the result names?** `check_identity()` answers
  three questions for a spectrum ID, each `pass`, `fail` or `unverifiable`: the run named is the
  file the reader was built from (equal names, a `_calibrated`-type suffix allowed, a shared
  prefix not); the scan carries the result's charge and its selected ion is a whole number of
  isotope spacings from the observed m/z; and a dependent scan was triggered from this scan, read
  from the instrument's own record (`master scan number`, which msconvert writes on each
  dependent scan) and not inferred from m/z and scan order. `require_identity()` raises
  `IdentityError` unless all pass, and a scan with no trigger record is `unverifiable`, never a
  pass. `master_scan()` and `triggered_children()` expose the record. Nothing existing changes:
  `pair_hcd_ethcd`, the cache's `pairs` table and `find_mzml_file` behave as before.
- **`mzml_utils.topdown`: top-down glycoproteoforms.** `Proteoform` (sequence, disulfide bonds,
  a glycan composition per site) gives masses and `terminal_fragments()`: b/y/c/z ions with the
  glycan on the fragments that hold the site (full, every remnant of a ladder, or none), and with
  the disulfide rule applied, so a cleavage inside an intact loop is not listed as a released
  fragment unless asked for. `intact_species()` is the chain with each glycan remnant and
  optional water or ammonia loss. `match_fragments()` matches isotope envelopes at every charge
  to centroids, `hydrogen_shifts=(0, 1)` fits the z-dot / z-dot+H mix of electron-based
  dissociation, and `decoy_match_counts()` repeats the search with shifted masses as the chance
  level. Two helpers deal with the glycan mass lattice: `shared_explanations()` names the other
  candidates on the same peaks and `apportion_overlaps()` fits overlapping candidates together.
  `average_profile()`, `centroid_profile()` and `charge_overlay()` work on profile scans;
  `glycoform_masses()` and `assign_masses()` list every composition within tolerance.
  `unidec_deconvolve()` calls UniDec in its own environment (UniDec 9 needs numpy 2); it is
  optional, and was run end to end with UniDec 9.0.2 on macOS (see its docstring for what the
  engine needs there). No new dependency.
- **Uncapped MS1 from the RAW file.** `spectrum_cache.patch_ms1()` / `python -m
  mzml_utils.spectrum_cache patch-ms1` replaces every MS1 scan's peaks in a spectrum cache with the
  full centroid list read from the Thermo RAW (`mzml_utils.thermo_raw`, RawFileReader under Mono;
  the DLLs are found, not shipped). It undoes a per-scan "N most intense" cap from the conversion
  preset and refuses anything else: same MS1 scans and RTs, every cached peak a RAW peak, the
  cached ones the RAW's most intense, re-capping the patched scan reproduces the cache bit for bit,
  and MS2 rows byte-identical (digest before and after). `mz_mode="calibrated"` handles caches
  built from MSFragger's `*_calibrated.mzML`: kept peaks stay, the removed ones get the scan's own
  calibration curve (held-out error p99 under 0.2 ppm). Provenance goes into the cache meta
  (`ms1_patch`: RAW path, size, sha256, cap undone, peaks before/after).
- `open_spectra(db, ms1_cap=N)` / `SpectrumCache(ms1_cap=N)` serve MS1 re-capped with
  `cap_peaks()` (msconvert's rule, ties at the threshold excluded), so one tool can run on capped
  and uncapped MS1 side by side. `ms1_cap_status()` / `warn_if_ms1_capped()` tell a tool when its
  MS1 is capped and unpatched.
- `recorded_precursor_ms1(scan)` on `MzMLReader` and `SpectrumCache`: the MS1 scan the
  precursor element records (`spectrumRef`), checked to exist and be MS1, else the nearest
  earlier MS1 with the reason. `find_best_ms1` (strongest of the neighbours) is unchanged.
- Match provenance: `MatchedIon.origin` (`deisotoped` / `raw` / `raw_fallback`, set by
  `canonical_match`) and `match_peaks(exclusive=False)` / `canonical_match(exclusive=False)`,
  which report a peak once per identity it fits instead of giving it to the first in priority
  order. Defaults are unchanged.
- `mzml_utils.ms1quant`: precursor MS1 intensity, IonQuant-like (sum of the top-3 isotope-cluster
  scans within rttol; nearest peak per isotope within mztol; minscans, minisotopes), parameters
  from `fragpipe.workflow`. Ported from NGlycoMM's `ms1_xic_extractor.py` and identical to it on
  9,215 of 9,215 precursors of its validation fraction. Reports top-3, apex, area, apex RT and,
  on capped MS1, `apex_floor_ratio` / `cap_censored`.
- `mzml_utils.chrom_extract`: `extract_chromatograms()` takes a peak table (rows with an m/z
  and RT window plus any annotation columns) and extracts one chromatogram per row and run in
  one pass per run, carrying every row column through; `chromatogram_rows()` flattens the
  result for a DataFrame. The Python counterpart of `chromExtract()` in the Bioconductor
  package Chromatograms (Louail et al., Anal Chem 2026).
- `peak_boundary()`, `peak_metrics()` / `PeakMetrics`, `beta_values()`: peak boundaries,
  in-boundary area, FWHM, asymmetry, S/N, prominence and Kumler's beta shape metrics, ported
  from the Chromatograms, MsQuality and MetaboCoreUtils R sources and pinned against them
  (`tests/data/r_peak_reference.json`). Deviations from R are opt-in: `contains_rt=` (the
  peak containing an MS2 time), `apex_window=`, `nearest_valley=` (R's left boundary runs to
  the start of a zero-filled trace).
- `iter_spectra(ms_level=, rt_range=)` on both readers; `SpectrumCache` filters in SQL, so an MS1
  sweep never decodes the MS2 scans. `extract_xics` pushes its filters down when the reader
  accepts them.
- `mzml_utils.isotopes`: `isotope_distribution()` computes the isotope envelope of an elemental
  composition (any element in `pyteomics.mass.nist_mass`), with the centroid mass of each peak.
- `coelution_score()` and `isotope_trace_evidence()`: trace-level MS1 evidence that a precursor's
  isotopes co-elute, and whether a trace one isotope below the assigned monoisotopic peak does.
- `Spectrum.ion_injection_time`, populated by both the indexed mzML reader and the spectrum cache (#2).
- `XIC.fwhm` and `XIC.points_across_peak` for chromatographic peak-width QC (#3).
- Isobaric reporter-ion extraction (`mzml_utils.reporters`).
- `mzml_utils.structure`: one resolver for every structure database (AlphaFold DB, PDBe,
  SWISS-MODEL, AlphaFill) via 3D-Beacons, plus UniProt features, InterPro domains and
  UniProt↔PDB residue mapping.
- `mzml_utils.open_spectra()` — the single cache-aware reader: a local `SpectrumCache` when a
  co-located `spectra_cache/<stem>.spectra.db` exists, else an indexed `MzMLReader`.
- Spectrum cache is fail-closed: `info`/`is_stale` are source-blind, `verify` refuses a
  network-share source without an explicit local override and exits non-zero on mismatch.
- Continuous integration (GitHub Actions, offline pytest on Python 3.10 and 3.13).
- `CITATION.cff`.

### Changed
- **`pair_hcd_ethcd` pairs by the instrument's trigger record first.** A dependent scan that
  carries the Thermo trailer "Master Scan Number" (scan dict key `master_scan`, or read from the
  file with the new `reader=` argument) is paired with the scan that record names. The older rule,
  closest precursor m/z within the MS1 cycle, now applies only to a scan with no record, raises a
  `UserWarning` that counts such pairs, and is labelled per scan through `sources=`. The older rule
  named the wrong scan when one precursor was fragmented twice in a cycle (11 of 5,983 pairs in a
  run with five EThcD scans per HCD scan) and could not follow a dependent scan into the next
  cycle. `all_children=True` returns every dependent scan of an HCD scan; the default return, one
  scan per HCD scan (the last), is unchanged. MSFragger's `_calibrated` mzML keeps no trigger
  record: pass the reader of the run's own file.
- Minimum supported Python is now 3.10. Python 3.9 is end-of-life, and pyteomics ≥ 5.0 (the
  mzML backend) no longer imports on it — caught by the first CI run.
- The structure renderer refuses to guess a topology from a glycan composition.
- Main-only git workflow: pre-commit branch guard and `scripts/dev-setup.sh`.

### Fixed
- **`OXONIUM_IONS['HexNAc-Fuc']` is 350.1446, not 350.1340.** The old value was 30 ppm below the ion's
  formula (C8H13NO5 + C6H10O4 residues + H+), outside a 20 ppm window. Every pure-sugar ion in the
  table is now tested against its elemental formula.
- **`identity.check_pair()` without a trigger record.** A scan that carries no trigger record
  was called "unverifiable" before its isolation m/z and charge were compared with the parent's,
  so a caller's override for unverifiable pairs let a scan of another precursor through. Two
  scans isolated at different m/z or charge are now a fail whether or not a record exists;
  "unverifiable" is left for a pair that shares both. Found on real data with the single-scan
  annotation tool.
- **`topdown.unidec_deconvolve()` with a relative work folder.** UniDec is started inside the
  work folder, so a relative folder made every path of the job relative to itself and the folder
  was doubled. The folder is resolved first. Found on the first run through a working engine;
  a test captures the call, and a second one runs the engine where UniDec is installed.
- `XIC.area` docstring said "peak area"; it integrates the whole trace (use `peak_metrics`
  for the area between peak boundaries).
- XIC area under numpy ≥ 2 (the `trapz` fallback was evaluated eagerly).
- `pyteomics[xml]` is declared as the dependency; a plain `pyteomics` install could not import the package.
- README development-install clone URL pointed at a non-existent GitHub user (#5).

## [0.1.0] - 2026-02-11

### Added
- Initial release: indexed mzML reading, ion search, theoretical fragment calculation and
  peak matching, HCD/EThcD scan pairing, deisotoping, spectral similarity and averaging,
  extracted ion chromatograms, protease definitions.

[Unreleased]: https://github.com/lfu46/mzml-utils/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/lfu46/mzml-utils/releases/tag/v0.1.0
