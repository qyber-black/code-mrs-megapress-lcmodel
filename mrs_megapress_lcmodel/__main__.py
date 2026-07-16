from __future__ import annotations

import argparse
import json
import math
import os
import sys
from pathlib import Path

from .archive import archive_inputs_available, prepare_archive_jobs
from .benchmark_matrix import benchmark_arms, benchmark_dat_arms, benchmark_quant_grid_arms, compare_archive_raw_matrix, compare_ground_truth_matrix, export_benchmark_results, run_benchmark_matrix
from .biggaba import collect_biggaba_results, collect_press_results, prepare_biggaba_jobs
from .collect import collect_tables
from .compare import (
    compare_archive,
    compare_benchmark,
    write_per_metabolite_metric_summary,
    write_secondary_metric_summary,
)
from .config import resolve_paths
from .dicom_raw import DICOM_PREPROCESS_PROFILES, prepare_dicom_jobs
from .decoder_diagnostics import diagnose_decoder_window_roundtrip
from .decoder_hybrid import prepare_decoder_hybrid_jobs, run_decoder_hybrid
from .inventory import (
    benchmark_sample_inventory,
    load_benchmark_series_config,
    scanner_dat_inventory,
    series_raw_sample_coverage,
    write_csv,
)
from .input_registry import INPUT_DATASETS, install_dataset, selected_datasets
from .series_info import INFO_JSON_FILENAME, write_benchmark_info_json
from .inputs import input_status, write_input_status
from .lcmodel import run_jobs
from .pairwise import compare_pairwise_raw_matrix
from .plots import plot_concentration_errors, plot_pairwise_spectra
from .preprocess import PREPROCESS_PROFILES
from .raw_compare import compare_generated_raw_sources, compare_raw_sources
from .scanner_diagnostics import diagnose_scanner_edit_states
from .scanner_dat import DEFAULT_SCANNER_RAW_SCALE, RAW_SCALE_MODES, RAW_TRANSFORMS, SCANNER_RECONSTRUCTION_PROFILES, prepare_scanner_dat_manifest, prepare_scanner_raw_jobs
from .setup_lcmodel import OFFICIAL_SOURCE_URL, setup_lcmodel
from .controls import CONTROL_PROFILES
from . import __version__


def add_common_paths(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--benchmark-root", type=Path, default=None)
    parser.add_argument("--basis-root", type=Path, default=None)


def main() -> None:
    parser = argparse.ArgumentParser(prog="mrs-megapress-lcmodel")
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_setup = sub.add_parser("setup-lcmodel", help="Download and build LCModel from the official source zip.")
    p_setup.add_argument("--install-dir", type=Path, default=Path(".cache/lcmodel"))
    p_setup.add_argument("--source-url", default=OFFICIAL_SOURCE_URL)
    p_setup.add_argument("--source-zip", type=Path, default=None)
    p_setup.add_argument("--force", action="store_true")

    p_inv = sub.add_parser("inventory", help="Write benchmark input inventory CSV.")
    add_common_paths(p_inv)
    p_inv.add_argument("--source", choices=["benchmark-samples", "scanner-dat"], required=True)
    p_inv.add_argument("--output", type=Path, required=True)

    p_check = sub.add_parser("check-inputs", help="Report configured external input paths and whether they exist.")
    add_common_paths(p_check)
    p_check.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_check.add_argument("--archive-raw-root", type=Path, default=None)
    p_check.add_argument("--output", type=Path, default=None)

    p_install_inputs = sub.add_parser("install-inputs", help="Install or describe external input datasets.")
    p_install_inputs.add_argument("--dataset", action="append", choices=sorted(INPUT_DATASETS), default=[])
    p_install_inputs.add_argument("--all-public", action="store_true", help="Process all inputs using public sources where automated.")
    p_install_inputs.add_argument("--all-internal", action="store_true", help="Process all inputs using internal mirrors where configured.")
    p_install_inputs.add_argument("--mode", choices=["public", "internal"], default="public")
    p_install_inputs.add_argument("--root", type=Path, default=Path("external"))
    p_install_inputs.add_argument("--dry-run", action="store_true")
    p_install_inputs.add_argument("--check", action="store_true", help="Check existing input checkout status without cloning.")
    p_install_inputs.add_argument("--fetch", action="store_true", help="Fetch remote refs before checking whether a Git input is up to date.")
    p_install_inputs.add_argument("--update", action="store_true", help="Update existing Git checkout with git pull --ff-only and git lfs pull.")
    p_install_inputs.add_argument("--force", action="store_true")
    p_install_inputs.add_argument(
        "--no-lfs-pull",
        action="store_true",
        help="Skip Git LFS downloads; clones use GIT_LFS_SKIP_SMUDGE=1.",
    )

    p_info_json = sub.add_parser(
        "write-benchmark-info-json",
        help="Write per-series info.json files in the benchmark tree.",
    )
    add_common_paths(p_info_json)
    p_info_json.add_argument("--overwrite", action="store_true")

    p_archive = sub.add_parser("prepare-archive", help="Prepare archived LCModel replay jobs.")
    add_common_paths(p_archive)
    p_archive.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_archive.add_argument("--archive-raw-root", type=Path, default=None)
    p_archive.add_argument("--output", type=Path, required=True)
    p_archive.add_argument("--variant", choices=["off", "diff", "both"], default="both")
    p_archive.add_argument("--limit", type=int, default=0)

    p_dicom = sub.add_parser("prepare-dicom", help="Prepare LCModel jobs from benchmark DICOM/IMA folders.")
    add_common_paths(p_dicom)
    p_dicom.add_argument("--output", type=Path, required=True)
    p_dicom.add_argument("--variant", choices=["off", "diff", "both"], default="both")
    p_dicom.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-archive-refined")
    p_dicom.add_argument("--preprocess", choices=DICOM_PREPROCESS_PROFILES, default="none")
    p_dicom.add_argument("--key", default="210387309")
    p_dicom.add_argument("--limit-series", type=int, default=0)
    p_dicom.add_argument("--limit-spectra", type=int, default=0)

    p_dat = sub.add_parser("prepare-scanner-dat", help="Inventory scanner .dat files and write conversion manifest.")
    add_common_paths(p_dat)
    p_dat.add_argument("--output", type=Path, required=True)

    p_scanner_raw = sub.add_parser("prepare-scanner-raw", help="Convert Siemens scanner .dat files to LCModel RAW/control jobs.")
    add_common_paths(p_scanner_raw)
    p_scanner_raw.add_argument("--output", type=Path, required=True)
    p_scanner_raw.add_argument("--variant", choices=["off", "diff", "both"], default="both")
    p_scanner_raw.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-archive-refined")
    p_scanner_raw.add_argument("--key", default="210387309")
    p_scanner_raw.add_argument("--coil-combine", choices=["water", "svd"], default="water")
    p_scanner_raw.add_argument("--preprocess", choices=PREPROCESS_PROFILES, default="none")
    p_scanner_raw.add_argument("--reconstruction-profile", choices=SCANNER_RECONSTRUCTION_PROFILES, default="water-combine")
    p_scanner_raw.add_argument("--raw-transform", choices=RAW_TRANSFORMS, default="conjugate")
    p_scanner_raw.add_argument(
        "--raw-scale",
        type=float,
        default=DEFAULT_SCANNER_RAW_SCALE,
        help="Multiply scanner-derived FIDs before LCModel RAW export (default matches Makefile: 3e8).",
    )
    p_scanner_raw.add_argument(
        "--raw-scale-mode",
        choices=RAW_SCALE_MODES,
        default="fixed",
        help="fixed uses --raw-scale directly; sample-max scales all exported sample variants to max magnitude --raw-scale.",
    )
    p_scanner_raw.add_argument("--edit-off-ide", type=int, default=1, help="Edit-off state value on the selected two-state Twix edit counter.")
    p_scanner_raw.add_argument("--edit-on-ide", type=int, default=0, help="Edit-on state value on the selected two-state Twix edit counter.")
    p_scanner_raw.add_argument("--series", action="append", default=[], help="Limit conversion to benchmark series id(s), e.g. E1 (repeatable).")
    p_scanner_raw.add_argument("--limit", type=int, default=0)
    p_scanner_raw.add_argument(
        "--water-scaling",
        action="store_true",
        help="Write a water-unsuppressed reference (data.h2o) and enable LCModel water scaling "
        "(dows=T/filh2o) for absolute concentrations, where a water reference is available.",
    )

    p_run = sub.add_parser("run", help="Run LCModel for prepared control.file jobs.")
    p_run.add_argument("--input", type=Path, required=True)
    p_run.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    p_run.add_argument("--limit", type=int, default=0)
    p_run.add_argument("--force", action="store_true")
    p_run.add_argument("--dry-run", action="store_true")
    p_run.add_argument("--no-auto-lcmodel", action="store_true", help="Fail instead of building LCModel when the default binary is missing.")
    p_run.add_argument("--lcmodel-install-dir", type=Path, default=Path(".cache/lcmodel"))

    p_collect = sub.add_parser("collect", help="Collect LCModel out.table files into one long CSV.")
    p_collect.add_argument("--input", type=Path, required=True)
    p_collect.add_argument("--output", type=Path, default=None)

    p_compare = sub.add_parser("compare-archive", help="Compare an archive replay long CSV with archived aggregate CSVs.")
    p_compare.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_compare.add_argument("--long-csv", type=Path, required=True)
    p_compare.add_argument("--output", type=Path, required=True)

    p_compare_bm = sub.add_parser("compare-benchmark", help="Compare regenerated benchmark LCModel results with archived CSVs.")
    p_compare_bm.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_compare_bm.add_argument("--long-csv", type=Path, required=True)
    p_compare_bm.add_argument("--output-dir", type=Path, required=True)

    p_secondary = sub.add_parser(
        "compare-benchmark-secondary",
        help="Write %%SD-gated and reference-ratio secondary GABA metrics from a long CSV.",
    )
    p_secondary.add_argument("--long-csv", type=Path, required=True)
    p_secondary.add_argument("--output", type=Path, required=True)
    p_secondary.add_argument("--sd-gate", type=int, default=50, help="Max GABA %%SD to count a spectrum as measured.")

    p_permetab = sub.add_parser(
        "compare-per-metabolite",
        help="Write per-(series, variant, metabolite) metrics for all metabolites from a long CSV.",
    )
    p_permetab.add_argument("--long-csv", type=Path, required=True)
    p_permetab.add_argument("--output", type=Path, required=True)
    p_permetab.add_argument("--sd-gate", type=int, default=50)

    p_raw_compare = sub.add_parser("compare-raw-sources", help="Compare archived LCModel RAW files with generated benchmark RAW files.")
    p_raw_compare.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_raw_compare.add_argument("--archive-raw-root", type=Path, default=None)
    p_raw_compare.add_argument("--generated-root", type=Path, required=True)
    p_raw_compare.add_argument("--output-dir", type=Path, required=True)

    p_generated_raw_compare = sub.add_parser("compare-generated-raw-sources", help="Compare two generated benchmark RAW trees.")
    p_generated_raw_compare.add_argument("--left-root", type=Path, required=True)
    p_generated_raw_compare.add_argument("--right-root", type=Path, required=True)
    p_generated_raw_compare.add_argument("--output-dir", type=Path, required=True)

    p_pairwise_raw = sub.add_parser("compare-pairwise-raw-matrix", help="Compare every matched pair of benchmark-matrix RAW arms.")
    p_pairwise_raw.add_argument("--run-root", type=Path, required=True)
    p_pairwise_raw.add_argument("--output-dir", type=Path, required=True)
    p_pairwise_raw.add_argument("--arm", action="append", default=[], help="Limit to selected arm id(s); repeatable.")

    p_pairwise_plots = sub.add_parser("plot-pairwise-spectra", help="Plot pairwise spectral overlays and residuals from a pairwise detail CSV.")
    p_pairwise_plots.add_argument("--detail-csv", type=Path, required=True)
    p_pairwise_plots.add_argument("--output-dir", type=Path, required=True)
    p_pairwise_plots.add_argument("--pair", action="append", default=[], help="Limit to pair id(s), e.g. dicom-none__vs__scanner-none.")
    p_pairwise_plots.add_argument("--variant", action="append", choices=["off", "diff"], default=[])
    p_pairwise_plots.add_argument("--series", action="append", default=[])
    p_pairwise_plots.add_argument("--limit", type=int, default=0)
    p_pairwise_plots.add_argument("--dpi", type=int, default=220)

    p_conc_plots = sub.add_parser(
        "plot-concentration-errors",
        help="Plot per-metabolite concentration MAE (mean +/- std) and per-series GABA MAE from published CSVs.",
    )
    p_conc_plots.add_argument("--results-dir", type=Path, required=True)
    p_conc_plots.add_argument("--output-dir", type=Path, required=True)
    p_conc_plots.add_argument("--dpi", type=int, default=150)

    p_scanner_diag = sub.add_parser("diagnose-scanner-edit-states", help="Compare scanner .dat edit-state candidates with reference RAW spectra.")
    add_common_paths(p_scanner_diag)
    p_scanner_diag.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_scanner_diag.add_argument("--archive-raw-root", type=Path, default=None)
    p_scanner_diag.add_argument("--generated-root", type=Path, default=None)
    p_scanner_diag.add_argument("--output-dir", type=Path, required=True)
    p_scanner_diag.add_argument("--coil-combine", choices=["water", "svd"], default="water")
    p_scanner_diag.add_argument("--raw-transform", choices=RAW_TRANSFORMS, default="conjugate")
    p_scanner_diag.add_argument("--raw-scale", type=float, default=DEFAULT_SCANNER_RAW_SCALE)
    p_scanner_diag.add_argument("--limit", type=int, default=0)

    p_matrix = sub.add_parser("run-benchmark-matrix", help="Prepare, run, and compare all LCModel input arms against benchmark concentrations.")
    add_common_paths(p_matrix)
    p_matrix.add_argument("--output", type=Path, required=True)
    p_matrix.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_matrix.add_argument("--archive-raw-root", type=Path, default=None)
    p_matrix.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    p_matrix.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-archive-refined")
    p_matrix.add_argument("--key", default="210387309")
    p_matrix.add_argument("--limit-series", type=int, default=0)
    p_matrix.add_argument("--limit-spectra", type=int, default=0)
    p_matrix.add_argument("--series", action="append", default=[], help="Limit matrix to benchmark series id(s), e.g. E6 (repeatable).")
    p_matrix.add_argument("--include-archive", action="store_true", help="Also include archived LCModel RAW as a matrix arm; archive replay is normally separate.")
    p_matrix.add_argument("--skip-archive", action="store_true", help=argparse.SUPPRESS)
    p_matrix.add_argument("--force", action="store_true")

    p_gt_matrix = sub.add_parser("compare-ground-truth-matrix", help="Compare existing benchmark-matrix arm outputs against benchmark concentrations.")
    add_common_paths(p_gt_matrix)
    p_gt_matrix.add_argument("--run-root", type=Path, required=True)
    p_gt_matrix.add_argument("--output-dir", type=Path, required=True)

    p_raw_matrix = sub.add_parser("compare-archive-raw-matrix", help="Compare benchmark-matrix arm RAW files against archived LCModel RAW where available.")
    add_common_paths(p_raw_matrix)
    p_raw_matrix.add_argument("--run-root", type=Path, required=True)
    p_raw_matrix.add_argument("--output-dir", type=Path, required=True)
    p_raw_matrix.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_raw_matrix.add_argument("--archive-raw-root", type=Path, default=None)

    p_export = sub.add_parser("export-benchmark-results", help="Publish benchmark-matrix CSVs to results/.")
    add_common_paths(p_export)
    p_export.add_argument("--run-root", type=Path, required=True)
    p_export.add_argument("--output", type=Path, required=True)
    p_export.add_argument("--run-id", required=True)

    p_dat_matrix = sub.add_parser("run-benchmark-dat-profiles", help="Run scanner .dat preprocessing profile matrix with reference arms.")
    add_common_paths(p_dat_matrix)
    p_dat_matrix.add_argument("--output", type=Path, required=True)
    p_dat_matrix.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_dat_matrix.add_argument("--archive-raw-root", type=Path, default=None)
    p_dat_matrix.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    p_dat_matrix.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-archive-refined")
    p_dat_matrix.add_argument("--key", default="210387309")
    p_dat_matrix.add_argument("--limit-series", type=int, default=0)
    p_dat_matrix.add_argument("--limit-spectra", type=int, default=0)
    p_dat_matrix.add_argument("--series", action="append", default=[], help="Limit matrix to benchmark series id(s), e.g. E6 (repeatable).")
    p_dat_matrix.add_argument("--skip-reference", action="store_true")
    p_dat_matrix.add_argument(
        "--dicom-reference",
        action="store_true",
        help="Include dicom-none reference arm when --skip-reference is set.",
    )
    p_dat_matrix.add_argument(
        "--preprocess-subset",
        default="",
        help="Comma-separated DAT preprocess profiles to run instead of the full catalog.",
    )
    p_dat_matrix.add_argument("--force", action="store_true")

    p_quant_grid = sub.add_parser(
        "run-benchmark-quant-grid",
        help="Run source x preprocess quantification grid (dicom, scanner_dat, archived_raw).",
    )
    add_common_paths(p_quant_grid)
    p_quant_grid.add_argument("--output", type=Path, required=True)
    p_quant_grid.add_argument("--archive-root", type=Path, default=Path("archive"))
    p_quant_grid.add_argument("--archive-raw-root", type=Path, default=None)
    p_quant_grid.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    p_quant_grid.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-archive-refined")
    p_quant_grid.add_argument("--key", default="210387309")
    p_quant_grid.add_argument("--limit-series", type=int, default=0)
    p_quant_grid.add_argument("--limit-spectra", type=int, default=0)
    p_quant_grid.add_argument("--series", action="append", default=[], help="Limit matrix to benchmark series id(s).")
    p_quant_grid.add_argument(
        "--scanner-preprocess-subset",
        default="",
        help="Comma-separated DAT preprocess profiles (default: full DAT catalog).",
    )
    p_quant_grid.add_argument(
        "--dicom-preprocess-subset",
        default="",
        help="Comma-separated DICOM preprocess profiles (default: full DICOM catalog).",
    )
    p_quant_grid.add_argument("--skip-archive", action="store_true")
    p_quant_grid.add_argument("--force", action="store_true")

    p_bgref = sub.add_parser(
        "biggaba-reference",
        help="Score a Big GABA run against the published reference values (GABA+/Cr).",
    )
    p_bgref.add_argument("--output", type=Path, required=True,
                         help="Run dir containing biggaba_subject_results.csv.")

    p_biggaba = sub.add_parser(
        "run-biggaba",
        help="Prepare, run, and aggregate Big GABA in-vivo MEGA-PRESS quantification (Siemens).",
    )
    add_common_paths(p_biggaba)
    p_biggaba.add_argument("--biggaba-root", type=Path, default=Path(os.environ.get("BIGGABA_ROOT", "external/data-biggaba")))
    p_biggaba.add_argument("--output", type=Path, required=True)
    p_biggaba.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    p_biggaba.add_argument("--acquisition", default="megapress", choices=["megapress", "press"])
    p_biggaba.add_argument(
        "--vendors", default="Siemens",
        help="Comma-separated vendors to process (GE,Philips,Siemens); only Siemens is implemented.",
    )
    p_biggaba.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-biggaba")
    p_biggaba.add_argument("--basis-tag", default="kasier", help="Difference basis tag (kasier|govindaraju).")
    p_biggaba.add_argument("--key", default="210387309")
    p_biggaba.add_argument("--limit", type=int, default=0)
    p_biggaba.add_argument("--no-water-scaling", action="store_true", help="Disable water-referenced (absolute) quantification.")
    p_biggaba.add_argument("--no-tissue-correction", action="store_true", help="Disable per-subject tissue/relaxation water-scaling correction.")
    p_biggaba.add_argument("--noise-decorrelation", action="store_true", help="Whiten coils by the FID-tail noise covariance before combine (optimal-SNR/GLS; marginal here).")
    p_biggaba.add_argument("--prepare-only", action="store_true", help="Write jobs but do not run LCModel.")
    p_biggaba.add_argument("--force", action="store_true")

    p_fitchallenge = sub.add_parser(
        "run-fitchallenge",
        help="Run + score the ISMRM 2016 fitting-challenge synthetic PRESS datasets vs ground truth.",
    )
    p_fitchallenge.add_argument("--root", type=Path, default=Path(os.environ.get("FITCHALLENGE_ROOT", "external/data-fitchallenge")))
    p_fitchallenge.add_argument("--output", type=Path, required=True)
    p_fitchallenge.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    p_fitchallenge.add_argument("--limit", type=int, default=0)
    p_fitchallenge.add_argument("--prepare-only", action="store_true", help="Write jobs but do not run LCModel.")
    p_fitchallenge.add_argument("--force", action="store_true")

    p_wand = sub.add_parser(
        "run-wand",
        help="Run + aggregate WAND 3T MEGA-PRESS quantification (reuses the Big GABA Siemens pipeline).",
    )
    add_common_paths(p_wand)
    p_wand.add_argument("--wand-root", type=Path, default=Path(os.environ.get("WAND_ROOT", "external/data-wand")))
    p_wand.add_argument("--output", type=Path, required=True)
    p_wand.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    p_wand.add_argument("--regions", default="", help="Comma-separated voxels (default all: occipital,smleft,rightauditory,anteriorcingulate).")
    p_wand.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-biggaba")
    p_wand.add_argument("--key", default="210387309")
    p_wand.add_argument("--limit", type=int, default=0)
    p_wand.add_argument("--no-water-scaling", action="store_true", help="Disable water-referenced quantification.")
    p_wand.add_argument("--prepare-only", action="store_true", help="Write jobs but do not run LCModel.")
    p_wand.add_argument("--force", action="store_true")

    p_refit = sub.add_parser(
        "refit-megapress",
        help="Re-fit an existing MEGA-PRESS run's DIFF jobs with another approach (control profile / "
             "difference basis tag), reusing the reconstruction - for the make-quant approach comparison.",
    )
    add_common_paths(p_refit)
    p_refit.add_argument("--source", type=Path, required=True, help="Existing run dir (with reconstructed RAW).")
    p_refit.add_argument("--output", type=Path, required=True)
    p_refit.add_argument("--profile", choices=CONTROL_PROFILES, required=True)
    p_refit.add_argument("--basis-tag", default="", help="Override the difference basis tag (kasier|govindaraju).")
    p_refit.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))

    p_decoder_hybrid_prepare = sub.add_parser(
        "prepare-decoder-hybrid",
        help="Prepare full-spectrum LCModel jobs with the DICOM model-window replaced by decoder tensors.",
    )
    add_common_paths(p_decoder_hybrid_prepare)
    p_decoder_hybrid_prepare.add_argument("--decoder-export", type=Path, required=True)
    p_decoder_hybrid_prepare.add_argument("--metadata", type=Path, required=True)
    p_decoder_hybrid_prepare.add_argument("--output", type=Path, required=True)
    p_decoder_hybrid_prepare.add_argument("--variant", choices=["off", "diff", "both"], default="both")
    p_decoder_hybrid_prepare.add_argument("--source", choices=["roundtrip", "denoised", "both"], default="both")
    p_decoder_hybrid_prepare.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-archive-refined")
    p_decoder_hybrid_prepare.add_argument("--key", default="210387309")
    p_decoder_hybrid_prepare.add_argument("--fit-window", choices=["full", "decoder"], default="full")
    p_decoder_hybrid_prepare.add_argument("--limit-series", type=int, default=0)
    p_decoder_hybrid_prepare.add_argument("--limit-spectra", type=int, default=0)

    p_decoder_hybrid = sub.add_parser(
        "run-decoder-hybrid",
        help="Prepare, run, collect, and score full-spectrum decoder-hybrid LCModel jobs.",
    )
    add_common_paths(p_decoder_hybrid)
    p_decoder_hybrid.add_argument("--decoder-export", type=Path, required=True)
    p_decoder_hybrid.add_argument("--metadata", type=Path, required=True)
    p_decoder_hybrid.add_argument("--output", type=Path, required=True)
    p_decoder_hybrid.add_argument("--results", type=Path, default=None)
    p_decoder_hybrid.add_argument("--binary", type=Path, default=Path(".cache/lcmodel/bin/lcmodel"))
    p_decoder_hybrid.add_argument("--variant", choices=["off", "diff", "both"], default="both")
    p_decoder_hybrid.add_argument("--source", choices=["roundtrip", "denoised", "both"], default="both")
    p_decoder_hybrid.add_argument("--control-profile", choices=CONTROL_PROFILES, default="megapress-archive-refined")
    p_decoder_hybrid.add_argument("--key", default="210387309")
    p_decoder_hybrid.add_argument("--fit-window", choices=["full", "decoder"], default="full")
    p_decoder_hybrid.add_argument("--limit-series", type=int, default=0)
    p_decoder_hybrid.add_argument("--limit-spectra", type=int, default=0)
    p_decoder_hybrid.add_argument("--force", action="store_true")

    p_decoder_diag = sub.add_parser(
        "diagnose-decoder-window",
        help="Compare decoder-window RAW replacements against exported original/decoded tensors.",
    )
    p_decoder_diag.add_argument("--run-root", type=Path, required=True)
    p_decoder_diag.add_argument("--decoder-export", type=Path, required=True)
    p_decoder_diag.add_argument("--metadata", type=Path, required=True)
    p_decoder_diag.add_argument("--output", type=Path, required=True)

    args = parser.parse_args()

    if args.command == "setup-lcmodel":
        binary = setup_lcmodel(args.install_dir, source_url=args.source_url, source_zip=args.source_zip, force=args.force)
        print(binary)
        return

    if args.command == "run":
        print(run_jobs(
            args.input,
            args.binary,
            limit=args.limit,
            force=args.force,
            dry_run=args.dry_run,
            auto_setup=not args.no_auto_lcmodel,
            install_dir=args.lcmodel_install_dir,
        ))
        return

    if args.command == "collect":
        print(collect_tables(args.input, args.output))
        return

    if args.command == "compare-archive":
        print(compare_archive(args.archive_root, args.long_csv, args.output))
        return

    if args.command == "compare-benchmark":
        print(compare_benchmark(args.archive_root, args.long_csv, args.output_dir))
        return

    if args.command == "compare-benchmark-secondary":
        print(write_secondary_metric_summary(args.long_csv, args.output, sd_gate=args.sd_gate))
        return

    if args.command == "compare-per-metabolite":
        print(write_per_metabolite_metric_summary(args.long_csv, args.output, sd_gate=args.sd_gate))
        return

    if args.command == "compare-raw-sources":
        compare_paths = resolve_paths(archive_raw_root=args.archive_raw_root)
        raw_root = compare_paths.archive_raw_root or args.archive_root / "raw"
        print(compare_raw_sources(args.archive_root, raw_root, args.generated_root, args.output_dir))
        return

    if args.command == "compare-generated-raw-sources":
        print(compare_generated_raw_sources(args.left_root, args.right_root, args.output_dir))
        return

    if args.command == "compare-pairwise-raw-matrix":
        arms = {value.strip() for arg in args.arm for value in arg.split(",") if value.strip()} or None
        print(compare_pairwise_raw_matrix(args.run_root, args.output_dir, arms=arms))
        return

    if args.command == "plot-concentration-errors":
        written = plot_concentration_errors(args.results_dir, args.output_dir, dpi=args.dpi)
        print(f"wrote {len(written)} concentration-error plot(s) to {args.output_dir}")
        return

    if args.command == "plot-pairwise-spectra":
        pairs = {value.strip() for arg in args.pair for value in arg.split(",") if value.strip()} or None
        variants = {value.strip() for arg in args.variant for value in arg.split(",") if value.strip()} or None
        series = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
        print(plot_pairwise_spectra(
            args.detail_csv,
            args.output_dir,
            pairs=pairs,
            variants=variants,
            series=series,
            limit=args.limit,
            dpi=args.dpi,
        ))
        return

    paths = resolve_paths(
        benchmark_root=getattr(args, "benchmark_root", None),
        basis_root=getattr(args, "basis_root", None),
        archive_raw_root=getattr(args, "archive_raw_root", None),
    )

    if args.command == "inventory":
        rows = benchmark_sample_inventory(paths.benchmark_root) if args.source == "benchmark-samples" else scanner_dat_inventory(paths.benchmark_root)
        write_csv(args.output, rows)
        print(f"wrote {len(rows)} rows to {args.output}")
        return

    if args.command == "check-inputs":
        if args.output:
            print(write_input_status(paths, args.output, archive_root=args.archive_root))
        else:
            rows = input_status(paths, archive_root=args.archive_root)
            width = max(len(row["name"]) for row in rows)
            for row in rows:
                marker = row.get("status") or ("OK" if row["exists"] == "yes" else "MISSING")
                print(f"{row['name']:<{width}}  {marker:<7}  {row['path']}")
                if marker in {"MISSING", "PARTIAL"} and row.get("public_source"):
                    print(f"{'':<{width}}  needed   {row.get('needed_for', '')}")
                    print(f"{'':<{width}}  public   {row.get('public_source', '')}")
                    print(f"{'':<{width}}  install  {row.get('public_install', '')}")
                    if row.get("internal_install"):
                        print(f"{'':<{width}}  internal {row.get('internal_install', '')}")
                    if row.get("missing"):
                        print(f"{'':<{width}}  missing  {row.get('missing', '')}")
        if paths.benchmark_root.is_dir():
            selection = load_benchmark_series_config(paths.benchmark_root, validate=True)
            if selection.ready:
                print(
                    "benchmark_layout     OK       "
                    f"{len(selection.ready)} series with info.json, selected DICOM folder, and RAW/"
                )
            for series_id, reason in sorted(selection.excluded.items()):
                print(f"benchmark_layout     FAIL     {series_id}: {reason}")
            for series_id, info in sorted(selection.ready.items()):
                covered, total = series_raw_sample_coverage(paths.benchmark_root, series_id, info.dicom_folder)
                print(
                    f"benchmark_layout     INFO     {series_id}: "
                    f"stage1={info.stage1.profile} family={info.sequence_family} dicom={info.dicom_folder}"
                )
                if covered < total:
                    print(
                        f"benchmark_layout     NOTE     {series_id}: "
                        f"{covered}/{total} DICOM samples have matching scanner RAW folders"
                    )
            legacy_dicom = sorted(paths.benchmark_root.glob("E*/dicom.json"))
            if legacy_dicom:
                print(
                    "benchmark_layout     FAIL     "
                    f"legacy dicom.json still present ({len(legacy_dicom)} series); remove after info.json migration"
                )
                sys.exit(1)
            if not selection.ready:
                print("benchmark_layout     FAIL     no benchmark series passed layout checks")
                sys.exit(1)
            if selection.excluded:
                sys.exit(1)
        return

    if args.command == "install-inputs":
        mode = "internal" if args.all_internal else args.mode
        datasets = selected_datasets(args.dataset, all_public=args.all_public, all_internal=args.all_internal)
        for dataset in datasets:
            print(f"{dataset.dataset_id}: {dataset.label} ({dataset.size})")
            install_dataset(
                dataset,
                mode=mode,
                external_root=args.root,
                dry_run=args.dry_run,
                force=args.force,
                lfs_pull=not args.no_lfs_pull,
                check_only=args.check,
                update=args.update,
                fetch=args.fetch,
            )
        return

    if args.command == "write-benchmark-info-json":
        written = write_benchmark_info_json(paths.benchmark_root, overwrite=args.overwrite)
        for series_id, dicom_folder, stage1_profile in written:
            print(f"{series_id}: {dicom_folder} stage1={stage1_profile}")
        print(f"Wrote {len(written)} {INFO_JSON_FILENAME} file(s) under {paths.benchmark_root}")
        return

    if args.command == "prepare-archive":
        raw_root = paths.archive_raw_root or args.archive_root / "raw"
        written = prepare_archive_jobs(
            args.archive_root,
            raw_root,
            paths.basis_root,
            args.output,
            variant=args.variant,
            limit=args.limit,
            benchmark_root=paths.benchmark_root,
        )
        print(f"wrote {written} archived LCModel job(s) to {args.output}")
        return

    if args.command == "prepare-dicom":
        written = prepare_dicom_jobs(
            paths.benchmark_root,
            paths.basis_root,
            args.output,
            variant=args.variant,
            control_profile=args.control_profile,
            preprocess=args.preprocess,
            key=args.key,
            limit_series=args.limit_series,
            limit_spectra=args.limit_spectra,
        )
        print(f"wrote {written} DICOM benchmark LCModel job(s) to {args.output}")
        return

    if args.command == "prepare-scanner-dat":
        print(prepare_scanner_dat_manifest(paths.benchmark_root, args.output))
        return

    if args.command == "diagnose-scanner-edit-states":
        raw_root = paths.archive_raw_root or args.archive_root / "raw"
        print(diagnose_scanner_edit_states(
            paths.benchmark_root,
            args.output_dir,
            archive_root=args.archive_root if args.archive_root else None,
            archive_raw_root=raw_root if raw_root else None,
            generated_root=args.generated_root,
            coil_combine=args.coil_combine,
            raw_transform=args.raw_transform,
            raw_scale=args.raw_scale,
            limit=args.limit,
        ))
        return

    if args.command == "prepare-scanner-raw":
        series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
        written = prepare_scanner_raw_jobs(
            paths.benchmark_root,
            paths.basis_root,
            args.output,
            variant=args.variant,
            control_profile=args.control_profile,
            key=args.key,
            coil_combine=args.coil_combine,
            edit_off_ide=args.edit_off_ide,
            edit_on_ide=args.edit_on_ide,
            preprocess=args.preprocess,
            reconstruction_profile=args.reconstruction_profile,
            raw_scale=args.raw_scale,
            raw_scale_mode=args.raw_scale_mode,
            raw_transform=args.raw_transform,
            limit=args.limit,
            series_filter=series_filter,
            water_scaling=args.water_scaling,
        )
        print(f"wrote {written} scanner-derived LCModel job(s) to {args.output}")
        return

    if args.command == "prepare-decoder-hybrid":
        written = prepare_decoder_hybrid_jobs(
            paths.benchmark_root,
            paths.basis_root,
            args.decoder_export,
            args.metadata,
            args.output,
            variant=args.variant,
            control_profile=args.control_profile,
            key=args.key,
            source=args.source,
            fit_window=args.fit_window,
            limit_series=args.limit_series,
            limit_spectra=args.limit_spectra,
        )
        print(f"wrote {written} decoder-hybrid LCModel job(s) to {args.output}")
        return

    if args.command == "run-decoder-hybrid":
        print(run_decoder_hybrid(
            args.output,
            benchmark_root=paths.benchmark_root,
            basis_root=paths.basis_root,
            decoder_export=args.decoder_export,
            metadata_path=args.metadata,
            lcmodel_binary=args.binary,
            result_dir=args.results,
            control_profile=args.control_profile,
            key=args.key,
            variant=args.variant,
            source=args.source,
            limit_series=args.limit_series,
            limit_spectra=args.limit_spectra,
            fit_window=args.fit_window,
            force=args.force,
        ))
        return

    if args.command == "diagnose-decoder-window":
        print(diagnose_decoder_window_roundtrip(
            args.run_root,
            args.decoder_export,
            args.metadata,
            args.output,
        ))
        return

    if args.command == "run-benchmark-matrix":
        raw_root = paths.archive_raw_root or args.archive_root / "raw"
        arms = benchmark_arms(include_archive=args.include_archive and not args.skip_archive)
        series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
        print(run_benchmark_matrix(
            args.output,
            benchmark_root=paths.benchmark_root,
            basis_root=paths.basis_root,
            archive_root=args.archive_root,
            archive_raw_root=raw_root,
            lcmodel_binary=args.binary,
            control_profile=args.control_profile,
            key=args.key,
            arms=arms,
            limit_series=args.limit_series,
            limit_spectra=args.limit_spectra,
            series_filter=series_filter,
            force=args.force,
        ))
        return

    if args.command == "biggaba-reference":
        import csv as _csv
        from .biggaba import biggaba_reference_match, _write_biggaba_reference_report
        subject_csv = args.output / "biggaba_subject_results.csv"
        if not subject_csv.is_file():
            raise SystemExit(f"no biggaba_subject_results.csv under {args.output}")
        with subject_csv.open() as handle:
            rows = list(_csv.DictReader(handle))
        report = biggaba_reference_match(rows)
        _write_biggaba_reference_report(args.output / "biggaba_reference_match.md", report)
        (args.output / "biggaba_reference_match.json").write_text(json.dumps(report, indent=2, default=str))
        mae = report["max_normalised_mae"]
        cal = report["calibration_factor"]
        print(f"Big GABA vs published (GABA+/Cr, scale-invariant): calibration x{cal:.3f}  "
              f"max-normalised MAE = {mae:.3f}  "
              f"vendors {report['n_vendors_pass']}/{report['n_vendors_scored']} scored  "
              f"overall {'PASS' if report['overall_pass'] else 'FAIL'}")
        for r in report["rows"]:
            cal_mean = "n/a" if r["our_cal_mean"] != r["our_cal_mean"] else f"{r['our_cal_mean']:.3f}"
            tag = "match" if r["pass"] else ("MISS" if r["scored"] else f"n<{8}")
            print(f"  {r['vendor']:8} n={r['n_qc']:>3}  raw {r['our_raw_mean']:.3f} (CV {r['our_cv']:.0f}%)  "
                  f"cal {cal_mean}  pub {r['ref_mean']:.3f}  {tag}")
        return

    if args.command == "run-biggaba":
        vendors = tuple(v.strip() for v in args.vendors.split(",") if v.strip())
        written = prepare_biggaba_jobs(
            args.biggaba_root,
            paths.basis_root,
            args.output,
            acquisition=args.acquisition,
            vendors=vendors,
            control_profile=args.control_profile,
            key=args.key,
            water_scaling=not args.no_water_scaling,
            tissue_correction=not args.no_tissue_correction,
            noise_decorrelation=args.noise_decorrelation,
            basis_tag=args.basis_tag,
            limit=args.limit,
        )
        print(f"prepared {written} Big GABA jobs under {args.output}")
        if args.prepare_only:
            return
        run_jobs(args.output, args.binary, force=args.force)
        if args.acquisition == "press":
            # Unedited PRESS: single-spectrum relative-concentration report (no GABA+ diff).
            print(collect_press_results(args.output))
            report_md = args.output / "biggaba_press_report.md"
            if report_md.is_file():
                print(f"Big GABA PRESS relative concentrations -> {report_md}")
            return
        print(collect_biggaba_results(args.output))
        report_json = args.output / "biggaba_reference_match.json"
        if report_json.is_file():
            rep = json.loads(report_json.read_text())
            print(f"Big GABA vs published (GABA+/Cr, scale-invariant): calibration "
                  f"x{float(rep['calibration_factor']):.3f}, max-normalised MAE = "
                  f"{float(rep['max_normalised_mae']):.3f}, vendors "
                  f"{rep['n_vendors_pass']}/{rep['n_vendors_scored']} match, "
                  f"overall {'PASS' if rep['overall_pass'] else 'FAIL'} "
                  f"(see biggaba_reference_match.md)")
        return

    if args.command == "run-fitchallenge":
        from .fitchallenge import collect_fitchallenge_results, run_fitchallenge
        ran = run_fitchallenge(
            args.root,
            args.output,
            args.binary,
            limit=args.limit,
            force=args.force,
            prepare_only=args.prepare_only,
        )
        if args.prepare_only:
            print(f"prepared {ran} fitting-challenge LCModel job(s) under {args.output}")
            return
        print(f"ran {ran} fitting-challenge LCModel jobs under {args.output}")
        collect_fitchallenge_results(args.root, args.output)
        return

    if args.command == "run-wand":
        from .wand import WAND_REGIONS, discover_wand_subjects
        regions = tuple(r.strip() for r in args.regions.split(",") if r.strip()) or WAND_REGIONS
        subjects = discover_wand_subjects(args.wand_root, regions=regions)
        if not subjects:
            print(f"No WAND subjects found under {args.wand_root} "
                  f"(fetch with external/data-wand/tools/check_dataset.py sync)")
            return
        written = prepare_biggaba_jobs(
            args.wand_root, paths.basis_root, args.output,
            acquisition="megapress", vendors=("Siemens",),
            control_profile=args.control_profile, key=args.key,
            water_scaling=not args.no_water_scaling, tissue_correction=False,
            subjects=subjects, limit=args.limit,
        )
        print(f"prepared {written} WAND jobs under {args.output}")
        if args.prepare_only:
            return
        run_jobs(args.output, args.binary, force=args.force)
        print(collect_biggaba_results(args.output))
        return

    if args.command == "refit-megapress":
        from .biggaba import refit_megapress_profile
        paths = resolve_paths(args)
        refit_megapress_profile(
            args.source, args.output, args.profile, args.binary,
            basis_root=paths.basis_root if args.basis_tag else None,
            basis_tag=args.basis_tag or None,
        )
        print(f"re-fit {args.source} -> {args.output} with {args.profile}"
              + (f" / basis {args.basis_tag}" if args.basis_tag else ""))
        return

    if args.command == "compare-ground-truth-matrix":
        print(compare_ground_truth_matrix(paths.benchmark_root, args.run_root, args.output_dir))
        return

    if args.command == "compare-archive-raw-matrix":
        raw_root = paths.archive_raw_root or args.archive_root / "raw"
        print(compare_archive_raw_matrix(args.archive_root, raw_root, args.run_root, args.output_dir))
        return

    if args.command == "export-benchmark-results":
        print(export_benchmark_results(
            paths.benchmark_root,
            args.run_root,
            args.output,
            args.run_id,
        ))
        return

    if args.command == "run-benchmark-dat-profiles":
        raw_root = paths.archive_raw_root or args.archive_root / "raw"
        subset = tuple(
            value.strip()
            for part in args.preprocess_subset.split(",")
            for value in [part]
            if value.strip()
        ) or None
        series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
        arms = benchmark_dat_arms(
            include_reference=not args.skip_reference,
            preprocess_subset=subset,
            dicom_reference_only=bool(args.skip_reference and args.dicom_reference),
        )
        print(run_benchmark_matrix(
            args.output,
            benchmark_root=paths.benchmark_root,
            basis_root=paths.basis_root,
            archive_root=args.archive_root,
            archive_raw_root=raw_root,
            lcmodel_binary=args.binary,
            control_profile=args.control_profile,
            key=args.key,
            arms=arms,
            limit_series=args.limit_series,
            limit_spectra=args.limit_spectra,
            series_filter=series_filter,
            force=args.force,
        ))
        return

    if args.command == "run-benchmark-quant-grid":
        raw_root = paths.archive_raw_root or args.archive_root / "raw"
        scanner_subset = tuple(
            value.strip()
            for part in args.scanner_preprocess_subset.split(",")
            for value in [part]
            if value.strip()
        ) or None
        dicom_subset = tuple(
            value.strip()
            for part in args.dicom_preprocess_subset.split(",")
            for value in [part]
            if value.strip()
        ) or None
        series_filter = {value.strip() for arg in args.series for value in arg.split(",") if value.strip()} or None
        archive_available = archive_inputs_available(args.archive_root, raw_root)
        include_archive = not args.skip_archive and archive_available
        if not args.skip_archive and not archive_available:
            print(
                "INFO: skipping archived-raw benchmark arm because archive/LCM_OFF_ALL.csv, "
                "archive/LCM_DIFF_ALL.csv, archive/control, or archive RAW inputs are missing.",
                flush=True,
            )
        arms = benchmark_quant_grid_arms(
            scanner_profiles=scanner_subset,
            dicom_profiles=dicom_subset,
            include_archive=include_archive,
        )
        print(run_benchmark_matrix(
            args.output,
            benchmark_root=paths.benchmark_root,
            basis_root=paths.basis_root,
            archive_root=args.archive_root,
            archive_raw_root=raw_root,
            lcmodel_binary=args.binary,
            control_profile=args.control_profile,
            key=args.key,
            arms=arms,
            limit_series=args.limit_series,
            limit_spectra=args.limit_spectra,
            series_filter=series_filter,
            force=args.force,
        ))
        return


if __name__ == "__main__":
    main()
