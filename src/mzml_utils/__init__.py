"""
mzml-utils: Utilities for mzML mass spectrometry file processing.

Modules:
    reader     - mzML file I/O (indexed + sequential)
    ions       - Ion search, mass matching, tolerance calculations
    pairing    - MS1 cycle organisation, HCD-EThcD pairing
    identity   - Is this the spectrum the result names? File, precursor event, and the
                 instrument's own record of which scan triggered a dependent scan
    fragments  - Fragment ion calculator, peak matching, false match rate
    deisotope  - Averagine-scored deisotoping and MS1 envelope scoring
    isotopes   - Exact-composition isotope distributions (any element, e.g. Br)
    topdown    - Top-down glycoproteoforms (import as mzml_utils.topdown): fragments, envelopes, decoys
    xic        - Extracted ion chromatogram (XIC) extraction over a run, isotope
                 co-elution evidence for a precursor
    similarity - Spectral similarity metrics (cosine, entropy, KL, etc.)
    averaging  - Spectral averaging with outlier rejection and weighting
    proteases  - Protease definitions and in silico protein digestion
    constants  - Physical constants, amino acid masses, common ion lists
    utils      - Spectrum ID parsing, file finding, modification parsing
    structure  - Protein structure databases (AlphaFold, PDBe, UniProt,
                 InterPro) behind one resolver
    ms1quant   - Precursor MS1 intensity (IonQuant-like top-3), cap-censoring flag
    thermo_raw - Thermo RAW MS1 centroids via RawFileReader under Mono, for
                 spectrum_cache.patch_ms1 (undoing a per-scan peak cap)

``structure`` is imported lazily: it pulls in ``requests``, and the spectrum
side of this package has no use for HTTP. ``mzml_utils.structure`` and
``from mzml_utils.structure import ...`` both work as normal.
"""

__version__ = "0.1.0"

# reader
from .reader import MzMLReader, Spectrum, classify_activation

# spectrum cache -- cache-aware reader. open_spectra(path) is the SINGLE entry point
# for reading spectra: it returns a fast local SpectrumCache when a co-located
# <mzml_dir>/spectra_cache/<stem>.spectra.db exists, else a real MzMLReader (identical
# behaviour, same Spectrum objects). Build a cache once with build_cache().
from .spectrum_cache import (
    open_spectra,
    SpectrumCache,
    cache_path_for,
    build_cache,
    verify_cache,
    patch_ms1,
    ms1_cap_status,
    warn_if_ms1_capped,
    cap_peaks,
)

# MGF peak lists behind the same interface (open_spectra dispatches .mgf here), and MSn lineage
# (which MS2 an MS3 was taken from, for DSSO-type MS2-MS3 and SPS-MS3 data).
from .mgf import MGFReader, scan_from_title
from .msn import msn_chain, parent_scan

# ms1quant -- IonQuant-like precursor MS1 intensity (top-3 isotope-cluster scans), with a flag
# for results the per-scan peak cap may have censored. thermo_raw (Thermo RAW via Mono) is
# imported on use by spectrum_cache.patch_ms1.
from .ms1quant import Ms1QuantParams, Ms1Quant, Ms1Index, precursor_ms1, quantify_precursors

# ions
from .ions import (
    ppm_error,
    da_error,
    within_tolerance,
    find_ion,
    search_ions,
    ion_rank,
)

# pairing
from .pairing import (
    match_precursors,
    group_ms1_cycles,
    pair_hcd_ethcd,
    bin_and_sum_spectra,
    write_combined_etd_mzml,
)

# identity (the spectrum a search result names, checked before it is drawn or scored)
from .identity import (
    IdentityError,
    IdentityReport,
    check_identity,
    require_identity,
    check_file,
    check_precursor,
    check_pair,
    master_scan,
    triggered_children,
    source_name,
)

# reporters (isobaric quant)
from .reporters import (
    extract_reporters,
    extract_reporters_with_fallback,
    REPORTER_SETS,
    TMT_6PLEX,
    TMT_10PLEX,
    TMT_11PLEX,
    TMT_16PLEX,
    TMT_18PLEX,
    ITRAQ_4PLEX,
)

# fragments
from .fragments import (
    FragmentCalculator,
    TheoreticalIon,
    MatchedIon,
    FalseMatchRate,
    Modification,
    match_peaks,
    calculate_false_match_rate,
    calculate_annotation_statistics,
)

# deisotope
from .deisotope import deisotope, score_ms1_envelope, IsotopeCluster

# isotopes -- exact-composition isotope envelopes (what the averagine cannot express)
from .isotopes import isotope_distribution, IsotopeDistribution

# xic -- extracted ion chromatograms (intensity vs retention time)
from .xic import (
    extract_xic,
    extract_xics,
    XIC,
    ChromatogramSet,
    coelution_score,
    isotope_trace_evidence,
    IsotopeTraceEvidence,
    peak_boundary,
    peak_metrics,
    PeakMetrics,
    find_peaks,
    TracePeak,
    bridge_dropouts,
    beta_values,
)

# chrom_extract -- peak table -> chromatograms across many runs (chromExtract analogue)
from .chrom_extract import (
    extract_chromatograms,
    chromatogram_rows,
    ExtractedChromatogram,
    source_key,
)

# canonical match layer
from .match_context import (
    MatchContext,
    canonical_match,
    from_spectrum,
    from_arrays,
)

# constants (commonly used)
from .constants import (
    PROTON,
    H2O,
    NH3,
    NEUTRON_MASS,
    AA_MASSES,
    MOD_MASSES,
    OXONIUM_IONS,
)

# similarity
from .similarity import (
    spectral_similarity,
    pair_peaks,
    NormalizationScheme,
    SIMILARITY_METHODS,
)

# averaging
from .averaging import (
    average_spectra,
    OutlierRejectionMethod,
    WeightingScheme,
    AvgNormalization,
)

# proteases
from .proteases import (
    Protease,
    CleavageRule,
    dual_enzyme_digest,
    PROTEASES,
)

# utils
from .utils import parse_spectrum_id, find_mzml_file, parse_modifications

__all__ = [
    "patch_ms1", "ms1_cap_status", "warn_if_ms1_capped", "cap_peaks",
    "Ms1QuantParams", "Ms1Quant", "Ms1Index", "precursor_ms1", "quantify_precursors",
    # version
    "__version__",
    # reader
    "MzMLReader",
    "Spectrum",
    "classify_activation",
    # spectrum cache (cache-aware reader)
    "open_spectra",
    "SpectrumCache",
    "cache_path_for",
    "build_cache",
    "verify_cache",
    "MGFReader",
    "scan_from_title",
    "msn_chain",
    "parent_scan",
    # ions
    "ppm_error",
    "da_error",
    "within_tolerance",
    "find_ion",
    "search_ions",
    "ion_rank",
    # pairing
    "match_precursors",
    "group_ms1_cycles",
    "pair_hcd_ethcd",
    "bin_and_sum_spectra",
    "write_combined_etd_mzml",
    # identity
    "IdentityError",
    "IdentityReport",
    "check_identity",
    "require_identity",
    "check_file",
    "check_precursor",
    "check_pair",
    "master_scan",
    "triggered_children",
    "source_name",
    # reporters (isobaric quant)
    "extract_reporters",
    "extract_reporters_with_fallback",
    "REPORTER_SETS",
    "TMT_6PLEX",
    "TMT_10PLEX",
    "TMT_11PLEX",
    "TMT_16PLEX",
    "TMT_18PLEX",
    "ITRAQ_4PLEX",
    # fragments
    "FragmentCalculator",
    "TheoreticalIon",
    "MatchedIon",
    "FalseMatchRate",
    "Modification",
    "match_peaks",
    "calculate_false_match_rate",
    "calculate_annotation_statistics",
    # deisotope
    "deisotope",
    "score_ms1_envelope",
    "IsotopeCluster",
    # isotopes (exact-composition envelopes)
    "isotope_distribution",
    "IsotopeDistribution",
    # xic (extracted ion chromatograms)
    "extract_xic",
    "extract_xics",
    "XIC",
    "ChromatogramSet",
    "coelution_score",
    "isotope_trace_evidence",
    "IsotopeTraceEvidence",
    "peak_boundary",
    "peak_metrics",
    "PeakMetrics",
    "find_peaks",
    "TracePeak",
    "bridge_dropouts",
    "beta_values",
    # chrom_extract (peak table -> chromatograms across runs)
    "extract_chromatograms",
    "chromatogram_rows",
    "ExtractedChromatogram",
    "source_key",
    # constants
    "PROTON",
    "H2O",
    "NH3",
    "NEUTRON_MASS",
    "AA_MASSES",
    "MOD_MASSES",
    "OXONIUM_IONS",
    # similarity
    "spectral_similarity",
    "pair_peaks",
    "NormalizationScheme",
    "SIMILARITY_METHODS",
    # averaging
    "average_spectra",
    "OutlierRejectionMethod",
    "WeightingScheme",
    "AvgNormalization",
    # proteases
    "Protease",
    "CleavageRule",
    "dual_enzyme_digest",
    "PROTEASES",
    # utils
    "parse_spectrum_id",
    "find_mzml_file",
    "parse_modifications",
    # structure (lazy submodule)
    "structure",
]


def __getattr__(name: str):
    """Lazy submodule access (PEP 562).

    Keeps ``import mzml_utils`` free of the ``requests`` import for the many
    spectrum scripts that never touch a structure database.
    """
    if name == "structure":
        import importlib

        module = importlib.import_module(".structure", __name__)
        globals()["structure"] = module
        return module
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(list(globals()) + ["structure"])
