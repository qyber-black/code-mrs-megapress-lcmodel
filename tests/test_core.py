from __future__ import annotations

import contextlib
import csv
import io
import json
import subprocess
import sys
import tempfile
import unittest
import os
from pathlib import Path
from unittest.mock import MagicMock, patch

import numpy as np

from mrs_megapress_lcmodel.basis import BASIS_FILENAMES
from mrs_megapress_lcmodel.collect import collect_tables, parse_table
from mrs_megapress_lcmodel.config import resolve_paths
from mrs_megapress_lcmodel.controls import control_options, write_control, write_raw
from mrs_megapress_lcmodel.dicom_raw import load_sample_spectra
from mrs_megapress_lcmodel.inventory import is_megapress_dat, is_water_reference_dat
from mrs_megapress_lcmodel.lcmodel import run_jobs
from mrs_megapress_lcmodel.pairwise import compare_pairwise_raw_matrix
from mrs_megapress_lcmodel.plots import plot_pairwise_spectra
from mrs_megapress_lcmodel.preprocess import align_state, apply_frequency_phase, apply_klose_ecc, process_edit_transients
from mrs_megapress_lcmodel.raw_compare import compare_generated_raw_sources, compare_raw_sources, comparison_grid_metrics
from mrs_megapress_lcmodel.scanner_dat import (
    DEFAULT_SCANNER_RAW_SCALE,
    RAW_SCALE_MODES,
    SCANNER_RECONSTRUCTION_PROFILES,
    coil_weights_from_water,
    combine_coils,
    combine_coils_phasecor,
    convert_edit_dat,
    paired_edit_transients,
    prepare_scanner_raw_jobs,
    process_scan_preprocessed,
    read_twix_data,
    samples_before_echo,
    scale_spectra,
    select_pair_counter,
    twix_measurement,
)
from mrs_megapress_lcmodel.setup_lcmodel import build_lcmodel_source
from mrs_megapress_lcmodel.util import path_for_publish, repo_root


class CoreTests(unittest.TestCase):
    def test_basis_names_are_canonical(self) -> None:
        self.assertEqual(BASIS_FILENAMES["off"], "MEGAPRESS_edit_off_Siemens_3T.basis")
        self.assertEqual(BASIS_FILENAMES["diff"], "MEGAPRESS_difference_Siemens_3T_kasier.basis")

    def test_path_for_publish_is_portable(self) -> None:
        root = repo_root()
        self.assertEqual(
            path_for_publish(root / "archive" / "raw" / "E1-01-DIFF.RAW"),
            "archive/raw/E1-01-DIFF.RAW",
        )
        self.assertEqual(
            path_for_publish("/srv/data/Prj/MRS/code-mrsnet/data/basis-dist/lcmodel/megapress/x.basis"),
            "external/basis-dist/lcmodel/megapress/x.basis",
        )
        self.assertEqual(
            path_for_publish(root / ".cache" / "lcmodel" / "bin" / "lcmodel"),
            ".cache/lcmodel/bin/lcmodel",
        )

    def test_default_paths_are_repo_local_external_paths(self) -> None:
        with patch.dict("os.environ", {}, clear=True):
            paths = resolve_paths()
        self.assertIn("external", paths.benchmark_root.parts)
        self.assertIn("external", paths.basis_root.parts)
        self.assertEqual(paths.archive_raw_root, paths.results_root / "archive" / "raw")

    def test_control_profile_phantom_sets_vitro(self) -> None:
        self.assertIn(("vitro", "T"), control_options("phantom", "off"))
        self.assertIn(("ppmend", 0.2), control_options("archived-control", "diff"))
        self.assertEqual(control_options("archive", "diff"), control_options("archived-control", "diff"))
        self.assertEqual(control_options("paper-archive", "diff"), control_options("archived-control", "diff"))
        self.assertEqual(control_options("megapress", "diff"), control_options("manual-wide", "diff"))
        refined = control_options("megapress-archive-refined", "diff")
        self.assertIn(("sptype", "'mega-press-3'"), refined)
        self.assertIn(("sddegp", 0.0), refined)
        self.assertIn(("degppm", 0.0), refined)

    def test_control_profile_mm3co(self) -> None:
        # The mm3co diff profile synthesises the co-edited MM via CHSIMU and reports
        # GABA+ as the GABA+MM30 combination; the MM30 FWHM is per-vendor (14 Hz / HZPPPM).
        diff = dict(control_options("megapress-biggaba-mm3co", "diff", hzpppm=123.261177))
        self.assertEqual(diff["nsimul"], 2)
        self.assertEqual(diff["chsimu(1)"], "'MM09 @ 0.915 +- .02 FWHM= .085 < .1 +- .35 AMP= 3.'")
        self.assertEqual(diff["chsimu(2)"], "'MM30 @ 3.0 +- .02 FWHM= .085 < 0.11 +- .35 AMP= 2.'")
        self.assertEqual(diff["chcomb(3)"], "'GABA+MM30'")
        self.assertEqual(diff["dkntmn"], 0.25)  # looser than the stiff 0.55: MM is explicit now
        # GE (128 MHz) rounds the FWHM to the same 0.11 ppm.
        ge = dict(control_options("megapress-biggaba-mm3co", "diff", hzpppm=128.0))
        self.assertEqual(ge["chsimu(2)"], "'MM30 @ 3.0 +- .02 FWHM= .085 < 0.11 +- .35 AMP= 2.'")
        # diff variant requires hzpppm for the MM3co FWHM.
        with self.assertRaises(ValueError):
            control_options("megapress-biggaba-mm3co", "diff")
        # off variant is the unedited fit (no MM3co, stiff baseline preserved).
        self.assertIn(("dkntmn", 0.55), control_options("megapress-biggaba-mm3co", "off"))

    def test_write_raw_and_control(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            write_raw(root / "data.raw", [1 + 2j, 3 - 4j], "x")
            write_control(root / "control.file", root / "basis.basis", 2, 0.0005, 123.23, "key", "phantom", "off")
            self.assertIn("FMTDAT", (root / "data.raw").read_text())
            control = (root / "control.file").read_text()
            self.assertIn("nunfil=2", control)
            self.assertIn("vitro=T", control)

    def test_scanner_export_csv_reader(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            sample = Path(tmp)
            (sample / "MP_EDIT_OFF.csv").write_text(
                "WriteSpec2asc-v2\n"
                "ID,E14-01\n"
                "Pulse_sequence,EJA_MPRESS\n"
                "Transmitter_frequency,123250320\n"
                "Sampling_frequency,4000\n"
                "Center_ppm,4.70\n"
                "TE,68\n"
                "Samples,4\n"
                "t,0.000250,0.000500,0.000750,0.001000\n"
                "FID_real,1.0,2.0,3.0,4.0\n"
                "FID_imag,0.5,1.5,2.5,3.5\n"
            )
            spectra = load_sample_spectra(sample)
        self.assertEqual(sorted(spectra), ["edit_off"])
        spec = spectra["edit_off"]
        self.assertEqual(spec.id, "E14-01")
        self.assertEqual(len(spec.fid), 4)
        self.assertAlmostEqual(spec.sample_rate, 4000.0)
        self.assertAlmostEqual(spec.omega, 123.25032)

    def test_parse_lcmodel_concentration_table(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            table = Path(tmp) / "out.table"
            table.write_text(
                "header\n"
                "$$CONC\n"
                " Conc.  %SD /Cr  Metabolite\n"
                "  1.23   12%   0.45   GABA\n"
                "$$MISC\n"
            )
            rows = parse_table(table)
            self.assertEqual(rows[0]["metabolite"], "GABA")
            self.assertEqual(rows[0]["lcmodel_concentration"], 1.23)

    def test_scanner_dat_classification(self) -> None:
        self.assertTrue(is_megapress_dat(Path("meas_MID00123_FID00115_eja_svs_mpress.dat")))
        self.assertTrue(is_megapress_dat(Path("meas_MID00357_FID49741_svs_edit_68_invivo_BW1250Hz.dat")))
        self.assertFalse(is_megapress_dat(Path("meas_MID00125_FID00117_eja_svs_mpress_vapor_off.dat")))
        self.assertFalse(is_megapress_dat(Path("meas_MID00436_FID17099_AdjFre.dat")))
        self.assertTrue(is_water_reference_dat(Path("meas_MID00436_FID17099_AdjFre.dat")))

    def test_twix_measurement_errors_on_empty_mapvbvd_result(self) -> None:
        fake_mapvbvd = MagicMock()
        fake_mapvbvd.mapVBVD.return_value = []
        with patch.dict("sys.modules", {"mapvbvd": fake_mapvbvd}):
            with self.assertRaisesRegex(RuntimeError, "no usable Twix objects"):
                twix_measurement(Path("broken.dat"))

    def test_twix_measurement_wraps_mapvbvd_index_error(self) -> None:
        fake_mapvbvd = MagicMock()
        fake_mapvbvd.mapVBVD.side_effect = IndexError("index -1 is out of bounds for axis 0 with size 0")
        with patch.dict("sys.modules", {"mapvbvd": fake_mapvbvd}):
            with self.assertRaisesRegex(RuntimeError, "truncated or unreadable"):
                twix_measurement(Path("broken.dat"))

    def test_prepare_scanner_raw_jobs_skips_failed_conversion(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            benchmark_root = root / "benchmark"
            basis_root = root / "basis"
            basis_root.mkdir(parents=True)
            (basis_root / "MEGAPRESS_edit_off_Siemens_3T.basis").write_text("basis")
            (basis_root / "MEGAPRESS_difference_Siemens_3T_kasier.basis").write_text("basis")
            inventory_rows = [
                {
                    "series": "E12a",
                    "sequence_variant": "MEGA_Combi_WS_ON",
                    "index": "0",
                    "sample": "bad",
                    "edit_dat": str(benchmark_root / "bad.dat"),
                    "edit_dat_sha256": "",
                    "water_reference_dat": "",
                    "water_reference_sha256": "",
                    "status": "ok",
                },
                {
                    "series": "E1",
                    "sequence_variant": "MEGA_RAW_Combi_WS_ON",
                    "index": "0",
                    "sample": "good",
                    "edit_dat": str(benchmark_root / "good.dat"),
                    "edit_dat_sha256": "",
                    "water_reference_dat": "",
                    "water_reference_sha256": "",
                    "status": "ok",
                },
            ]
            from mrs_megapress_lcmodel.series_info import resolve_stage1_config

            series_config = {
                "E12a": MagicMock(
                    stage1=resolve_stage1_config("water-combine"),
                    sequence_family="unknown",
                ),
                "E1": MagicMock(
                    stage1=resolve_stage1_config("diffnaa-combine"),
                    sequence_family="wip_mega_raw",
                ),
            }
            fid = np.ones(8, dtype=np.complex128)
            meta = {"deltat": 0.0005, "hzpppm": 123.0, "preprocess_profile": "none"}
            with patch("mrs_megapress_lcmodel.scanner_dat.scanner_dat_inventory", return_value=inventory_rows):
                with patch("mrs_megapress_lcmodel.scanner_dat.load_benchmark_series_config") as load_config:
                    load_config.return_value.ready = series_config
                    with patch(
                        "mrs_megapress_lcmodel.scanner_dat.convert_edit_dat",
                        side_effect=[
                            RuntimeError("mapVBVD returned no usable Twix objects"),
                            ({"off": fid, "diff": fid}, meta),
                        ],
                    ):
                        written = prepare_scanner_raw_jobs(
                            benchmark_root,
                            basis_root,
                            root / "jobs",
                            variant="off",
                        )
            self.assertEqual(written, 1)

    def test_water_reference_for_edit_pairs_adjacent_adjfre(self) -> None:
        from mrs_megapress_lcmodel.inventory import water_reference_for_edit

        candidates = [
            Path("meas_MID00436_FID17099_AdjFre.dat"),
            Path("meas_MID00437_FID17100_eja_svs_mpress.dat"),
            Path("meas_MID00438_FID17101_AdjFre.dat"),
        ]
        water = water_reference_for_edit(candidates[1], candidates)
        self.assertEqual(water, candidates[0])

    def test_water_reference_for_edit_rejects_far_meas_prefix_match(self) -> None:
        from mrs_megapress_lcmodel.inventory import water_reference_for_edit

        edit = Path("meas_MID00437_FID17100_eja_svs_mpress.dat")
        candidates = [
            Path("meas_MID00100_FID10000_svs_se_WS_OFF.dat"),
            edit,
        ]
        self.assertIsNone(water_reference_for_edit(edit, candidates))

    def test_dat_preprocess_profiles_export_off_and_diff(self) -> None:
        import numpy as np

        from mrs_megapress_lcmodel.preprocess import process_edit_transients

        off = np.ones((16, 4), dtype=np.complex128)
        on = 2 * np.ones((16, 4), dtype=np.complex128)
        for profile in ("dat-b0-correct", "dat-off-only-align", "dat-combi-ws", "dat-realign-full"):
            spectra, meta = process_edit_transients(
                off,
                on,
                0.001,
                profile=profile,
                sequence_variant="MEGA_Combi_WS_ON",
                hzpppm=123.0,
            )
            self.assertIn("off", spectra)
            self.assertIn("diff", spectra)
            self.assertEqual(meta["preprocess_profile"], profile)
        _, combi_meta = process_edit_transients(
            off, on, 0.001, profile="dat-combi-ws", sequence_variant="MEGA_Combi_WS_ON"
        )
        self.assertEqual(combi_meta["preprocess_effective_profile"], "dat-b0-correct")

    def test_benchmark_dat_arms_include_new_profiles(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import benchmark_arms, benchmark_dat_arms
        from mrs_megapress_lcmodel.preprocess import DAT_PREPROCESS_PROFILES

        default_arms = benchmark_arms()
        self.assertEqual([arm.arm_id for arm in default_arms], ["dicom-none", "scanner-none"])

        arms = benchmark_dat_arms(include_reference=False)
        arm_ids = {arm.arm_id for arm in arms}
        self.assertIn("scanner-dat-b0-correct", arm_ids)
        self.assertIn("scanner-dat-combi-ws", arm_ids)
        self.assertIn("scanner-dat-realign-full", arm_ids)
        self.assertEqual(len(arms), len(DAT_PREPROCESS_PROFILES))

    def test_benchmark_dat_arms_dicom_reference_only(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import benchmark_dat_arms

        arms = benchmark_dat_arms(
            include_reference=False,
            preprocess_subset=("none",),
            dicom_reference_only=True,
        )
        arm_ids = [arm.arm_id for arm in arms]
        self.assertEqual(arm_ids, ["dicom-none", "scanner-none"])

    def test_load_series_info_prefers_raw_reconstruction(self) -> None:
        from mrs_megapress_lcmodel.series_info import load_series_info, write_series_info_json

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            series = root / "E1"
            (series / "MEGA_RAW_Combi_WS_ON" / "sample").mkdir(parents=True)
            (series / "MEGA_Combi_WS_ON" / "sample").mkdir(parents=True)
            (series / "RAW" / "sample").mkdir(parents=True)
            (series / "RAW" / "sample" / "edit.dat").write_text("x")
            write_series_info_json(
                series,
                dicom_folder="MEGA_RAW_Combi_WS_ON",
                sequence_family="wip_mega_raw",
                overwrite=True,
            )
            info = load_series_info(series)
            self.assertEqual(info.dicom_folder, "MEGA_RAW_Combi_WS_ON")
            self.assertEqual(info.stage1.profile, "diffnaa-combine")

    def test_load_benchmark_series_config_accepts_partial_raw_coverage(self) -> None:
        from mrs_megapress_lcmodel.inventory import load_benchmark_series_config, series_raw_sample_coverage
        from mrs_megapress_lcmodel.series_info import write_series_info_json

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            series = root / "E6"
            (series / "MEGA_Combi_WS_ON" / "sample_a").mkdir(parents=True)
            (series / "MEGA_Combi_WS_ON" / "sample_b").mkdir(parents=True)
            (series / "RAW" / "sample_a").mkdir(parents=True)
            (series / "RAW" / "sample_a" / "meas_mpress.dat").write_text("x")
            write_series_info_json(
                series,
                dicom_folder="MEGA_Combi_WS_ON",
                sequence_family="eja_mpress",
                overwrite=True,
            )
            selection = load_benchmark_series_config(root, validate=True)
            self.assertEqual(selection.ready["E6"].dicom_folder, "MEGA_Combi_WS_ON")
            self.assertEqual(selection.excluded, {})
            covered, total = series_raw_sample_coverage(root, "E6", "MEGA_Combi_WS_ON")
            self.assertEqual((covered, total), (1, 2))

    def test_load_benchmark_series_config_includes_complete_series(self) -> None:
        from mrs_megapress_lcmodel.inventory import load_benchmark_series_config
        from mrs_megapress_lcmodel.series_info import write_series_info_json

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            series = root / "E1"
            (series / "MEGA_RAW_Combi_WS_ON" / "sample").mkdir(parents=True)
            (series / "RAW" / "sample").mkdir(parents=True)
            (series / "RAW" / "sample" / "meas_mpress.dat").write_text("x")
            write_series_info_json(
                series,
                dicom_folder="MEGA_RAW_Combi_WS_ON",
                sequence_family="wip_mega_raw",
                overwrite=True,
            )
            selection = load_benchmark_series_config(root, validate=True)
            self.assertEqual(selection.ready["E1"].dicom_folder, "MEGA_RAW_Combi_WS_ON")
            self.assertEqual(selection.excluded, {})

    def test_resolve_stage1_presets(self) -> None:
        from mrs_megapress_lcmodel.series_info import resolve_stage1_config

        wip = resolve_stage1_config("diffnaa-combine")
        self.assertEqual(wip.edit_counter.off, 1)
        self.assertEqual(wip.edit_counter.on, 0)
        self.assertEqual(wip.coil_combine, "diff_naa")
        eja = resolve_stage1_config("phasecor-eco")
        self.assertEqual(eja.raw_scale, float(2**24))
        self.assertEqual(eja.coil_combine, "phasecor")

    def test_water_coil_weights_phase_and_normalise(self) -> None:
        water = np.zeros((4, 2, 1), dtype=np.complex64)
        water[0, :, 0] = [1 + 0j, 0 + 2j]
        weights = coil_weights_from_water(water)
        self.assertAlmostEqual(float(np.linalg.norm(np.abs(weights))), 1.0, places=6)
        combined = combine_coils(water, weights)
        self.assertGreater(combined[0, 0].real, 0)
        self.assertAlmostEqual(combined[0, 0].imag, 0.0, places=6)

    def test_preprocess_none_matches_direct_average(self) -> None:
        off = np.ones((8, 3), dtype=np.complex128)
        on = 2 * np.ones((8, 3), dtype=np.complex128)
        spectra, meta = process_edit_transients(off, on, 0.001, profile="none")
        np.testing.assert_allclose(spectra["off"], np.ones(8))
        np.testing.assert_allclose(spectra["diff"], np.ones(8))
        self.assertEqual(meta["preprocess_profile"], "none")

    def test_default_scanner_raw_scale_matches_makefile(self) -> None:
        self.assertEqual(DEFAULT_SCANNER_RAW_SCALE, 3e8)
        self.assertIn("phasecor-combine", SCANNER_RECONSTRUCTION_PROFILES)
        self.assertIn("sample-max", RAW_SCALE_MODES)

    def test_scanner_raw_scale_is_explicit_export_calibration(self) -> None:
        edit_data = np.ones((8, 1, 4), dtype=np.complex128) * (1 + 2j)
        edit_data[:, :, 2:] *= 3.0
        meta = {
            "deltat": 0.001,
            "hzpppm": 123.0,
            "_counters": {"Ide": np.array([0, 0, 1, 1])},
            "coils": 1,
            "acquisitions": 4,
        }
        with (
            patch("mrs_megapress_lcmodel.scanner_dat.read_twix_data", return_value=(edit_data, meta.copy())),
            patch("mrs_megapress_lcmodel.scanner_dat.coil_weights_from_svd", return_value=np.array([1.0 + 0.0j])),
        ):
            spectra, out_meta = convert_edit_dat(
                Path("edit.dat"),
                None,
                coil_combine="svd",
                edit_off_ide=0,
                edit_on_ide=1,
                raw_scale=10.0,
            )
        np.testing.assert_allclose(spectra["off"], 10.0 * np.ones(8) * (1 - 2j))
        np.testing.assert_allclose(spectra["diff"], 20.0 * np.ones(8) * (1 - 2j))
        self.assertEqual(out_meta["raw_scale"], 10.0)
        self.assertEqual(out_meta["raw_scale_mode"], "fixed")
        self.assertEqual(out_meta["raw_scale_effective"], 10.0)
        self.assertEqual(out_meta["raw_transform"], "conjugate")

    def test_sample_max_raw_scaling_uses_one_scale_for_all_variants(self) -> None:
        spectra, meta = scale_spectra(
            {
                "off": np.array([1 + 0j, 2 + 0j], dtype=np.complex128),
                "diff": np.array([4 + 0j, 1 + 0j], dtype=np.complex128),
            },
            raw_scale=8.0,
            raw_scale_mode="sample-max",
        )
        self.assertEqual(meta["raw_scale_mode"], "sample-max")
        self.assertEqual(meta["raw_scale_reference_max_magnitude"], 4.0)
        self.assertEqual(meta["raw_scale_effective"], 2.0)
        np.testing.assert_allclose(spectra["off"], [2 + 0j, 4 + 0j])
        np.testing.assert_allclose(spectra["diff"], [8 + 0j, 2 + 0j])

    def test_comparison_grid_metrics_resample_to_common_ppm_grid(self) -> None:
        metrics = comparison_grid_metrics(
            [1 + 0j, 0 + 0j, 0 + 0j, 0 + 0j],
            [1 + 0j] + [0 + 0j] * 7,
            {"deltat": 0.001, "hzpppm": 100.0},
            {"deltat": 0.0005, "hzpppm": 100.0},
        )
        self.assertGreater(metrics["comparison_grid_points"], 1)
        self.assertAlmostEqual(metrics["comparison_complex_correlation"], 1.0)
        self.assertAlmostEqual(metrics["comparison_relative_residual_after_scale"], 0.0)

    def test_coil_combine_water_without_reference_falls_back_to_svd(self) -> None:
        edit_data = np.ones((8, 1, 4), dtype=np.complex128)
        meta = {
            "deltat": 0.001,
            "hzpppm": 123.0,
            "_counters": {"Ide": np.array([0, 0, 1, 1])},
            "coils": 1,
            "acquisitions": 4,
        }
        with (
            patch("mrs_megapress_lcmodel.scanner_dat.read_twix_data", return_value=(edit_data, meta.copy())),
            patch("mrs_megapress_lcmodel.scanner_dat.coil_weights_from_svd", return_value=np.array([1.0 + 0.0j])),
        ):
            _, out_meta = convert_edit_dat(
                Path("edit.dat"),
                None,
                coil_combine="water",
                edit_off_ide=0,
                edit_on_ide=1,
            )
        self.assertTrue(out_meta["coil_combine_fallback"])
        self.assertEqual(out_meta["coil_combine_requested"], "water")
        self.assertEqual(out_meta["coil_weight_source"], "svd")

    def test_phasecor_pointwise_combination(self) -> None:
        edit = np.zeros((4, 2, 2), dtype=np.complex128)
        edit[:, 0, :] = 1.0 + 0.0j
        edit[:, 1, :] = 0.0 + 1.0j
        phasecor = np.zeros((4, 2, 1), dtype=np.complex128)
        phasecor[:, 0, 0] = 1.0 + 0.0j
        phasecor[:, 1, 0] = 0.0 + 1.0j
        combined = combine_coils_phasecor(edit, phasecor)
        self.assertEqual(combined.shape, (4, 2))
        self.assertTrue(np.all(combined.real > 0))
        np.testing.assert_allclose(combined.imag, 0.0, atol=1e-12)

    def test_convert_edit_dat_phasecor_reconstruction_uses_auxiliary(self) -> None:
        edit_data = np.zeros((8, 2, 4), dtype=np.complex128)
        edit_data[:, 0, :] = 1.0 + 0.0j
        edit_data[:, 1, :] = 0.0 + 1.0j
        phasecor = np.zeros((8, 2, 1), dtype=np.complex128)
        phasecor[:, 0, 0] = 1.0 + 0.0j
        phasecor[:, 1, 0] = 0.0 + 1.0j
        meta = {
            "deltat": 0.001,
            "hzpppm": 123.0,
            "_counters": {"Ide": np.array([0, 0, 1, 1])},
            "_auxiliary": {"phasecor": phasecor},
            "coils": 2,
            "acquisitions": 4,
        }
        with patch("mrs_megapress_lcmodel.scanner_dat.read_twix_data", return_value=(edit_data, meta.copy())) as mocked:
            spectra, out_meta = convert_edit_dat(
                Path("edit.dat"),
                None,
                coil_combine="svd",
                edit_off_ide=0,
                edit_on_ide=1,
                reconstruction_profile="phasecor-combine",
                raw_transform="identity",
            )
        self.assertTrue(mocked.call_args.kwargs["include_auxiliary"])
        self.assertTrue(out_meta["reconstruction_phasecor_available"])
        self.assertTrue(out_meta["reconstruction_pointwise_coil_combine"])
        self.assertEqual(out_meta["coil_weight_source"], "phasecor_pointwise")
        np.testing.assert_allclose(spectra["off"].imag, 0.0, atol=1e-12)

    def test_convert_edit_dat_rawcorrect_requests_twix_raw_data_correction(self) -> None:
        edit_data = np.ones((8, 1, 4), dtype=np.complex128)
        meta = {
            "deltat": 0.001,
            "hzpppm": 123.0,
            "_counters": {"Ide": np.array([0, 0, 1, 1])},
            "coils": 1,
            "acquisitions": 4,
        }
        with (
            patch("mrs_megapress_lcmodel.scanner_dat.read_twix_data", return_value=(edit_data, meta.copy())) as mocked,
            patch("mrs_megapress_lcmodel.scanner_dat.coil_weights_from_svd", return_value=np.array([1.0 + 0.0j])),
        ):
            _, out_meta = convert_edit_dat(
                Path("edit.dat"),
                None,
                coil_combine="svd",
                edit_off_ide=0,
                edit_on_ide=1,
                reconstruction_profile="rawcorrect-combine",
            )
        self.assertTrue(mocked.call_args.kwargs["raw_data_correct"])
        self.assertTrue(out_meta["reconstruction_raw_data_correct"])

    def test_select_pair_counter_uses_set_for_echo_edit_layout(self) -> None:
        counters = {
            "Eco": np.array([0, 1, 0, 1, 0, 1]),
            "Set": np.array([0, 0, 1, 1, 2, 2]),
            "Ave": np.zeros(6, dtype=int),
        }
        name, values = select_pair_counter(counters, "Eco", counters["Eco"], 1, 0)
        self.assertEqual(name, "Set")
        np.testing.assert_array_equal(values, counters["Set"])

    def test_paired_edit_transients_preserves_complete_pairs(self) -> None:
        combined = np.zeros((4, 6), dtype=np.complex128)
        for idx in range(6):
            combined[:, idx] = idx + 1
        counters = {
            "Eco": np.array([0, 1, 0, 1, 0, 1]),
            "Set": np.array([0, 0, 1, 1, 2, 2]),
        }
        off, on, meta = paired_edit_transients(combined, counters, "Eco", counters["Eco"], 1, 0)
        self.assertEqual(off.shape, (4, 3))
        self.assertEqual(on.shape, (4, 3))
        self.assertEqual(meta["scan_pair_counter"], "Set")
        np.testing.assert_allclose(off[0], [2, 4, 6])
        np.testing.assert_allclose(on[0], [1, 3, 5])

    def test_scan_preprocessed_profile_pairs_and_aligns(self) -> None:
        combined = np.ones((16, 6), dtype=np.complex128)
        combined[:, [1, 3, 5]] *= 2.0
        counters = {
            "Eco": np.array([0, 1, 0, 1, 0, 1]),
            "Set": np.array([0, 0, 1, 1, 2, 2]),
        }
        spectra, meta = process_scan_preprocessed(combined, counters, "Eco", counters["Eco"], 1, 0, 0.001)
        self.assertEqual(meta["scan_complete_pairs"], 3)
        self.assertFalse(meta["scan_pairing_fallback"])
        np.testing.assert_allclose(spectra["off"], np.ones(16) * 2.0)
        np.testing.assert_allclose(spectra["diff"], -np.ones(16))

    def test_collect_tables_writes_provenance_and_manifest(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            job = root / "E1" / "seq" / "0000_A" / "off"
            job.mkdir(parents=True)
            (job / "out.table").write_text(
                "header\n"
                "$$CONC\n"
                " Conc.  %SD /Cr  Metabolite\n"
                "  1.23   12%   0.45   GABA\n"
                "$$MISC\n"
            )
            meta = {
                "series": "E1",
                "index": 0,
                "variant": "off",
                "source": "scanner_dat",
                "control_profile": "megapress-archive-refined",
                "preprocess_profile": "phantom-megapress",
                "raw_transform": "conjugate",
                "raw_scale": 3e8,
                "coil_combine_fallback": True,
            }
            (job / "meta.json").write_text(json.dumps(meta))
            long_csv = collect_tables(root)
            long_text = long_csv.read_text()
            self.assertIn("preprocess_profile", long_text)
            self.assertIn("phantom-megapress", long_text)
            manifest = (root / "processing_manifest.csv").read_text()
            self.assertIn("coil_combine_fallback", manifest)
            self.assertIn("job_dir", manifest)

    def test_alignment_reduces_synthetic_drift(self) -> None:
        dwell = 0.001
        t = np.arange(128) * dwell
        base = np.exp(-t * 8) * np.exp(1j * 2 * np.pi * 35 * t)
        drifts = [(-4.0, 20.0), (0.0, 0.0), (3.0, -15.0), (5.0, 25.0)]
        transients = np.column_stack([
            apply_frequency_phase(base, dwell, shift, phase) for shift, phase in drifts
        ])
        before = np.linalg.norm(transients.mean(axis=1) - base) / np.linalg.norm(base)
        aligned = align_state(transients, dwell, iterations=2)
        after = np.linalg.norm(aligned.fids.mean(axis=1) - base) / np.linalg.norm(base)
        self.assertLess(after, before)
        self.assertEqual(aligned.fids.shape, transients.shape)

    def test_klose_ecc_removes_water_phase_ramp(self) -> None:
        dwell = 0.001
        phase = np.linspace(0, np.pi / 2, 16)
        water = np.exp(1j * phase)
        transients = np.ones((16, 2), dtype=np.complex128) * np.exp(1j * phase[:, None])
        corrected, applied = apply_klose_ecc(transients, water)
        self.assertTrue(applied)
        np.testing.assert_allclose(corrected.imag, 0.0, atol=1e-12)

    def test_lcmodel_source_build_falls_back_to_gfortran(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            source = root / "source"
            source.mkdir()
            (source / "LCModel.f").write_text("      END\n")
            fake_bin = root / "bin"
            fake_bin.mkdir()
            fake_gfortran = fake_bin / "gfortran"
            fake_gfortran.write_text(
                "#!/bin/sh\n"
                "out=''\n"
                "while [ \"$#\" -gt 0 ]; do\n"
                "  if [ \"$1\" = '-o' ]; then shift; out=\"$1\"; fi\n"
                "  shift\n"
                "done\n"
                "printf '#!/bin/sh\\n' > \"$out\"\n"
            )
            fake_gfortran.chmod(0o755)
            with patch.dict(os.environ, {"PATH": str(fake_bin)}, clear=True):
                binary, method = build_lcmodel_source(source)
            self.assertEqual(binary, source / "lcmodel")
            self.assertEqual(method, "gfortran:LCModel.f")
            self.assertTrue(binary.is_file())

    def test_lcmodel_run_resolves_relative_binary_before_chdir(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            binary = root / "fake-lcmodel"
            binary.write_text(
                "#!/bin/sh\n"
                "cat >/dev/null\n"
                "printf 'LCModel (fake)\\n$$CONC\\n' > out.table\n"
            )
            binary.chmod(0o755)
            job = root / "runs" / "job"
            job.mkdir(parents=True)
            (job / "control.file").write_text("$LCMODL\n $END\n")
            old_cwd = Path.cwd()
            try:
                os.chdir(root)
                summary = run_jobs(Path("runs"), Path("fake-lcmodel"))
            finally:
                os.chdir(old_cwd)
            self.assertTrue(summary.is_file())
            self.assertTrue((job / "out.table").is_file())

    def test_compare_ground_truth_matrix(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import BenchmarkArm, compare_ground_truth_matrix

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            benchmark_root = root / "benchmark"
            series_dir = benchmark_root / "E1" / "SEQ" / "GABA00"
            series_dir.mkdir(parents=True)
            (series_dir / "MP_EDIT_OFF.IMA").write_text("placeholder")
            (benchmark_root / "E1" / "info.json").write_text(
                json.dumps({
                    "dicom_folder": "SEQ",
                    "sequence_family": "wip_mega_raw",
                    "stage1": {"profile": "diffnaa-combine"},
                })
            )
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").parent.mkdir(parents=True)
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").write_text("x")
            (benchmark_root / "E1" / "concentrations.json").write_text(
                json.dumps({"GABA00": {"gaba": 1.0, "creatine": 8.0, "glutamine": 0.0, "glutamate": 0.0, "n-acetylaspartate": 15.0}})
            )
            arm = BenchmarkArm("dicom-none", "dicom", "none")
            arm_dir = root / "run" / "arms" / arm.arm_id
            job = arm_dir / "E1" / "SEQ" / "0000_GABA00" / "off"
            job.mkdir(parents=True)
            (job / "meta.json").write_text(json.dumps({"series": "E1", "index": 0, "variant": "off", "control_profile": "megapress-archive-refined"}))
            long_csv = arm_dir / "lcmodel_quantification_long.csv"
            with long_csv.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=["series", "index", "variant", "metabolite", "lcmodel_concentration", "sd_percent", "control_profile"],
                )
                writer.writeheader()
                for metab, value in [("Cr", 8.0), ("GABA", 1.2), ("Gln", 0.0), ("Glu", 0.0), ("NAA", 15.0)]:
                    writer.writerow({
                        "series": "E1",
                        "index": 0,
                        "variant": "off",
                        "metabolite": metab,
                        "lcmodel_concentration": value,
                        "sd_percent": 10,
                        "control_profile": "megapress-archive-refined",
                    })
            out = compare_ground_truth_matrix(benchmark_root, root / "run", root / "run" / "ground-truth-comparison", arms=[arm])
            summary = (out / "ground_truth_comparison_summary.csv").read_text()
            self.assertIn("dicom-none", summary)
            self.assertIn("overall", summary)

    def test_archive_row_parts(self) -> None:
        from mrs_megapress_lcmodel.concentrations import archive_row_parts

        self.assertEqual(archive_row_parts("E1-01"), ("E1", 0))
        self.assertEqual(archive_row_parts("E14-12"), ("E14", 11))
        self.assertIsNone(archive_row_parts("invalid"))

    def test_export_benchmark_results_per_arm_csv(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import BenchmarkArm, export_benchmark_results

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            benchmark_root = root / "benchmark"
            series_dir = benchmark_root / "E1" / "SEQ" / "GABA00"
            series_dir.mkdir(parents=True)
            (series_dir / "MP_EDIT_OFF.IMA").write_text("placeholder")
            (benchmark_root / "E1" / "info.json").write_text(
                json.dumps({
                    "dicom_folder": "SEQ",
                    "sequence_family": "wip_mega_raw",
                    "stage1": {"profile": "diffnaa-combine"},
                })
            )
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").parent.mkdir(parents=True)
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").write_text("x")
            (benchmark_root / "E1" / "concentrations.json").write_text(
                json.dumps({"GABA00": {"gaba": 1.0, "creatine": 8.0, "glutamine": 0.0, "glutamate": 0.0, "n-acetylaspartate": 15.0}})
            )
            arm = BenchmarkArm("dicom-none", "dicom", "none")
            arm_dir = root / "run" / "arms" / arm.arm_id
            long_csv = arm_dir / "lcmodel_quantification_long.csv"
            long_csv.parent.mkdir(parents=True)
            with long_csv.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=["series", "index", "id", "variant", "metabolite", "lcmodel_concentration", "sd_percent", "control_profile"],
                )
                writer.writeheader()
                for metab, value in [("Cr", 8.0), ("GABA", 1.2), ("Gln", 0.0), ("Glu", 0.0), ("NAA", 15.0)]:
                    writer.writerow({
                        "series": "E1",
                        "index": 0,
                        "id": "GABA00",
                        "variant": "off",
                        "metabolite": metab,
                        "lcmodel_concentration": value,
                        "sd_percent": 10,
                        "control_profile": "megapress-archive-refined",
                    })
            out = export_benchmark_results(benchmark_root, root / "run", root / "results", "test-run", arms=[arm])
            variant_csv = out / "variants" / "dicom-none.csv"
            self.assertTrue(variant_csv.is_file())
            with variant_csv.open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            row = rows[0]
            self.assertEqual(row["run_id"], "test-run")
            self.assertEqual(row["sample"], "GABA00")
            self.assertIn("Cr_truth", row)
            self.assertIn("GABA_nmae", row)
            self.assertIn("spectrum_overall_nmae", row)
            self.assertNotEqual(row["spectrum_overall_nmae"], "")

    def test_export_benchmark_mae_summary(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import BenchmarkArm, export_benchmark_results

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            benchmark_root = root / "benchmark"
            series_dir = benchmark_root / "E1" / "SEQ" / "GABA00"
            series_dir.mkdir(parents=True)
            (benchmark_root / "E1" / "info.json").write_text(
                json.dumps({
                    "dicom_folder": "SEQ",
                    "sequence_family": "wip_mega_raw",
                    "stage1": {"profile": "diffnaa-combine"},
                })
            )
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").parent.mkdir(parents=True)
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").write_text("x")
            (benchmark_root / "E1" / "concentrations.json").write_text(
                json.dumps({"GABA00": {"gaba": 1.0, "creatine": 8.0, "glutamine": 0.0, "glutamate": 0.0, "n-acetylaspartate": 15.0}})
            )
            arm = BenchmarkArm("dicom-none", "dicom", "none")
            arm_dir = root / "run" / "arms" / arm.arm_id
            long_csv = arm_dir / "lcmodel_quantification_long.csv"
            long_csv.parent.mkdir(parents=True)
            with long_csv.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=["series", "index", "id", "variant", "metabolite", "lcmodel_concentration", "sd_percent", "control_profile"],
                )
                writer.writeheader()
                for metab, value in [("Cr", 8.0), ("GABA", 1.0), ("Gln", 0.0), ("Glu", 0.0), ("NAA", 15.0)]:
                    writer.writerow({
                        "series": "E1",
                        "index": 0,
                        "id": "GABA00",
                        "variant": "off",
                        "metabolite": metab,
                        "lcmodel_concentration": value,
                        "sd_percent": 10,
                        "control_profile": "megapress-archive-refined",
                    })
            out = export_benchmark_results(benchmark_root, root / "run", root / "results", "test-run", arms=[arm])
            with (out / "benchmark_mae_summary.csv").open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            aggregations = {row["aggregation"] for row in rows}
            self.assertIn("metabolite", aggregations)
            self.assertIn("series", aggregations)
            self.assertFalse(any(row.get("metabolite") == "overall" for row in rows))
            series_rows = [row for row in rows if row["aggregation"] == "series"]
            self.assertEqual(series_rows[0]["series"], "E1")
            selection_path = out / "reconstruction_selection_summary.csv"
            self.assertTrue(selection_path.is_file())
            with selection_path.open(newline="") as handle:
                selection_rows = list(csv.DictReader(handle))
            self.assertEqual(selection_rows[0]["arm_id"], "dicom-none")
            self.assertIn("concentration_rank", selection_rows[0])

    def test_export_benchmark_results_copies_archive_raw_fidelity(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import BenchmarkArm, export_benchmark_results

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            benchmark_root = root / "benchmark"
            (benchmark_root / "E1" / "SEQ" / "GABA00").mkdir(parents=True)
            (benchmark_root / "E1" / "info.json").write_text(
                json.dumps({
                    "dicom_folder": "SEQ",
                    "sequence_family": "wip_mega_raw",
                    "stage1": {"profile": "diffnaa-combine"},
                })
            )
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").parent.mkdir(parents=True)
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").write_text("x")
            (benchmark_root / "E1" / "concentrations.json").write_text(
                json.dumps({"GABA00": {"gaba": 1.0, "creatine": 8.0, "glutamine": 0.0, "glutamate": 0.0, "n-acetylaspartate": 15.0}})
            )
            arm = BenchmarkArm("dicom-none", "dicom", "none")
            arm_dir = root / "run" / "arms" / arm.arm_id
            long_csv = arm_dir / "lcmodel_quantification_long.csv"
            long_csv.parent.mkdir(parents=True)
            with long_csv.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=["series", "index", "id", "variant", "metabolite", "lcmodel_concentration", "sd_percent", "control_profile"],
                )
                writer.writeheader()
                for metab, value in [("Cr", 8.0), ("GABA", 1.0), ("Gln", 0.0), ("Glu", 0.0), ("NAA", 15.0)]:
                    writer.writerow({
                        "series": "E1",
                        "index": 0,
                        "id": "GABA00",
                        "variant": "off",
                        "metabolite": metab,
                        "lcmodel_concentration": value,
                        "sd_percent": 10,
                        "control_profile": "megapress-archive-refined",
                    })
            fidelity_dir = root / "run" / "archive-raw-fidelity"
            fidelity_dir.mkdir(parents=True)
            with (fidelity_dir / "archive_raw_fidelity_summary.csv").open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=[
                        "arm_id", "input_source", "preprocess_profile", "variant", "matched", "byte_identical",
                        "mean_norm_ratio_generated_over_archive", "mean_complex_correlation",
                        "mean_relative_residual_after_scale", "raw_source_summary",
                    ],
                )
                writer.writeheader()
                writer.writerow({
                    "arm_id": "dicom-none",
                    "input_source": "dicom",
                    "preprocess_profile": "none",
                    "variant": "off",
                    "matched": 1,
                    "byte_identical": 0,
                    "mean_norm_ratio_generated_over_archive": 1.0,
                    "mean_complex_correlation": 0.99,
                    "mean_relative_residual_after_scale": 0.02,
                    "raw_source_summary": "x",
                })
            out = export_benchmark_results(benchmark_root, root / "run", root / "results", "test-run", arms=[arm])
            self.assertTrue((out / "archive_raw_fidelity_summary.csv").is_file())
            with (out / "reconstruction_selection_summary.csv").open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(rows[0]["archive_raw_mean_relative_residual_after_scale"], "0.02")
            self.assertEqual(rows[0]["archive_raw_fidelity_rank"], "1")

    def test_export_benchmark_results_copies_ground_truth(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import BenchmarkArm, export_benchmark_results

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            benchmark_root = root / "benchmark"
            (benchmark_root / "E1" / "SEQ" / "GABA00").mkdir(parents=True)
            (benchmark_root / "E1" / "info.json").write_text(
                json.dumps({
                    "dicom_folder": "SEQ",
                    "sequence_family": "wip_mega_raw",
                    "stage1": {"profile": "diffnaa-combine"},
                })
            )
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").parent.mkdir(parents=True)
            (benchmark_root / "E1" / "RAW" / "GABA00" / "meas_mpress.dat").write_text("x")
            (benchmark_root / "E1" / "concentrations.json").write_text(
                json.dumps({"GABA00": {"gaba": 1.0, "creatine": 8.0, "glutamine": 0.0, "glutamate": 0.0, "n-acetylaspartate": 15.0}})
            )
            arm = BenchmarkArm("dicom-none", "dicom", "none")
            arm_dir = root / "run" / "arms" / arm.arm_id
            long_csv = arm_dir / "lcmodel_quantification_long.csv"
            long_csv.parent.mkdir(parents=True)
            with long_csv.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=["series", "index", "id", "variant", "metabolite", "lcmodel_concentration", "sd_percent", "control_profile"],
                )
                writer.writeheader()
                writer.writerow({
                    "series": "E1",
                    "index": 0,
                    "id": "GABA00",
                    "variant": "off",
                    "metabolite": "GABA",
                    "lcmodel_concentration": 1.0,
                    "sd_percent": 10,
                    "control_profile": "megapress-archive-refined",
                })
            gt_dir = root / "run" / "ground-truth-comparison"
            gt_dir.mkdir(parents=True)
            (gt_dir / "ground_truth_comparison_summary.csv").write_text("arm_id,variant,metabolite\n")
            (gt_dir / "ground_truth_comparison_summary.md").write_text("# summary\n")
            (gt_dir / "ground_truth_comparison_detail.csv").write_text("arm_id,variant\n")
            out = export_benchmark_results(benchmark_root, root / "run", root / "results", "test-run", arms=[arm])
            self.assertTrue((out / "ground_truth_comparison_summary.csv").is_file())
            self.assertTrue((out / "ground_truth_comparison_summary.md").is_file())
            self.assertTrue((out / "ground_truth_comparison_detail.csv").is_file())
            manifest = json.loads((out / "manifest.json").read_text())
            self.assertIn("ground_truth_comparison_summary_csv", manifest)

    def test_arms_from_run_manifest(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import BenchmarkArm, arms_from_run_manifest

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp) / "run"
            root.mkdir()
            (root / "benchmark_matrix_manifest.json").write_text(json.dumps({
                "arms": [
                    {"arm_id": "dicom-none", "input_source": "dicom", "preprocess_profile": "none", "status": "ok"},
                    {"arm_id": "scanner-dat-b0-correct", "input_source": "scanner_dat", "preprocess_profile": "dat-b0-correct", "status": "ok"},
                    {"arm_id": "broken", "input_source": "scanner_dat", "preprocess_profile": "none", "status": "failed"},
                ],
            }))
            arms = arms_from_run_manifest(root)
            self.assertEqual(
                arms,
                [
                    BenchmarkArm("dicom-none", "dicom", "none"),
                    BenchmarkArm("scanner-dat-b0-correct", "scanner_dat", "dat-b0-correct"),
                ],
            )

    def test_dat_megapress_cleanup_profile(self) -> None:
        off = np.random.randn(128, 16) + 1j * np.random.randn(128, 16)
        on = off + 0.05 * (np.random.randn(128, 16) + 1j * np.random.randn(128, 16))
        water = off.mean(axis=1)
        spectra, meta = process_edit_transients(off, on, 0.001, profile="dat-phantom-cleanup", water_fid=water)
        self.assertIn("off", spectra)
        self.assertIn("diff", spectra)
        self.assertEqual(meta["preprocess_effective_profile"], "phantom-megapress")

    def test_write_results_doc_smoke(self) -> None:
        from mrs_megapress_lcmodel.release import write_results_doc as module

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            result_dir = root / "results" / "smoke"
            result_dir.mkdir(parents=True)
            (result_dir / "manifest.json").write_text(json.dumps({"run_id": "smoke", "control_profile": "megapress-archive-refined", "arms": []}))
            with (result_dir / "benchmark_mae_summary.csv").open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=[
                        "run_id", "arm_id", "input_source", "preprocess_profile", "variant",
                        "aggregation", "series", "metabolite", "mae", "matched_spectra",
                    ],
                )
                writer.writeheader()
                writer.writerow({
                    "run_id": "smoke",
                    "arm_id": "dicom-none",
                    "input_source": "dicom",
                    "preprocess_profile": "none",
                    "variant": "off",
                    "aggregation": "metabolite",
                    "series": "",
                    "metabolite": "GABA",
                    "mae": 0.1,
                    "matched_spectra": 1,
                })
                writer.writerow({
                    "run_id": "smoke",
                    "arm_id": "dicom-none",
                    "input_source": "dicom",
                    "preprocess_profile": "none",
                    "variant": "off",
                    "aggregation": "series",
                    "series": "E1",
                    "metabolite": "",
                    "mae": 0.2,
                    "matched_spectra": 1,
                })
            docs_dir = root / "docs"
            output = module.write_results_doc("smoke", result_dir, docs_dir=docs_dir)
            text = output.read_text()
            self.assertTrue(output.is_file())
            self.assertIn("Benchmark matrix results", text)
            self.assertIn("dicom-none", text)

    def test_write_overview_table_smoke(self) -> None:
        from mrs_megapress_lcmodel.release import write_overview_table as module

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            result_dir = root / "results" / "run"
            result_dir.mkdir(parents=True)
            with (result_dir / "reconstruction_selection_summary.csv").open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=[
                        "run_id",
                        "arm_id",
                        "input_source",
                        "preprocess_profile",
                        "variant",
                        "concentration_rank",
                        "concentration_overall_mae",
                        "concentration_matched_spectra",
                        "archive_raw_fidelity_rank",
                        "archive_raw_matched_spectra",
                        "archive_raw_mean_complex_correlation",
                        "archive_raw_mean_relative_residual_after_scale",
                        "comparison_grid_mean_complex_correlation",
                        "comparison_grid_mean_relative_residual_after_scale",
                    ],
                )
                writer.writeheader()
                writer.writerow({
                    "run_id": "run",
                    "arm_id": "scanner-none",
                    "input_source": "scanner_dat",
                    "preprocess_profile": "none",
                    "variant": "off",
                    "concentration_rank": "1",
                    "concentration_overall_mae": "0.2",
                    "concentration_matched_spectra": "2",
                    "archive_raw_fidelity_rank": "1",
                    "archive_raw_matched_spectra": "2",
                    "archive_raw_mean_complex_correlation": "0.9",
                    "archive_raw_mean_relative_residual_after_scale": "0.1",
                    "comparison_grid_mean_complex_correlation": "0.91",
                    "comparison_grid_mean_relative_residual_after_scale": "0.09",
                })
            csv_path, md_path = module.write_overview("run", result_dir, docs_dir=root / "docs")
            with csv_path.open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(rows[0]["source_label"], "scanner .dat reconstruction")
            self.assertIn("Benchmark Overview", md_path.read_text())

    def test_compare_generated_raw_sources(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left = root / "left" / "S" / "seq" / "0000_A" / "off"
            right = root / "right" / "S" / "seq" / "0000_A" / "off"
            left.mkdir(parents=True)
            right.mkdir(parents=True)
            write_raw(left / "data.raw", [1 + 0j, 0 + 1j], "left")
            write_raw(right / "data.raw", [2 + 0j, 0 + 2j], "right")
            meta = {"series": "S", "index": 0, "variant": "off", "source": "dicom", "nunfil": 2}
            (left / "meta.json").write_text(json.dumps(meta))
            meta = {"series": "S", "index": 0, "variant": "off", "source": "scanner_dat", "nunfil": 2}
            (right / "meta.json").write_text(json.dumps(meta))

            out = compare_generated_raw_sources(root / "left", root / "right", root / "out")
            summary = (out / "generated_raw_source_summary.csv").read_text()
            self.assertIn("off,1,0,2.0,1.0,0.0", summary)

    def test_compare_pairwise_raw_matrix(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for arm, source, scale in [
                ("dicom-none", "dicom", 1.0),
                ("scanner-none", "scanner_dat", 2.0),
            ]:
                path = root / "run" / "arms" / arm / "S" / "SEQ" / "0000_A" / "off"
                path.mkdir(parents=True)
                write_raw(path / "data.raw", [scale + 0j, 0 + scale * 1j, 0 + 0j, 0 + 0j], arm)
                (path / "meta.json").write_text(json.dumps({
                    "series": "S",
                    "index": 0,
                    "variant": "off",
                    "source": source,
                    "input_source": source,
                    "preprocess_profile": arm.split("-", 1)[1],
                    "nunfil": 4,
                    "deltat": 0.001,
                    "hzpppm": 100.0,
                }))
            archive_path = root / "archive.raw"
            write_raw(archive_path, [1 + 0j, 0 + 1j, 0 + 0j, 0 + 0j], "archive")
            archive_arm = root / "run" / "arms" / "archived-raw" / "off" / "S-01"
            archive_arm.mkdir(parents=True)
            (archive_arm / "control.file").write_text("$LCMODL\nnunfil=4\ndeltat=0.001\nhzpppm=100\n$END\n")
            (archive_arm / "meta.json").write_text(json.dumps({
                "series": "S",
                "index": 0,
                "variant": "off",
                "source": "archived_raw",
                "input_source": "archived_raw",
                "preprocess_profile": "archived",
                "archived_raw": str(archive_path),
            }))

            out = compare_pairwise_raw_matrix(root / "run", root / "out")
            with (out / "pairwise_raw_summary.csv").open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 3)
            scanner_pair = [row for row in rows if row["pair_id"] == "dicom-none__vs__scanner-none"][0]
            self.assertEqual(scanner_pair["matched"], "1")
            self.assertAlmostEqual(float(scanner_pair["mean_comparison_complex_correlation"]), 1.0)
            archive_pair = [row for row in rows if row["pair_id"] == "archived-raw__vs__dicom-none"][0]
            self.assertEqual(archive_pair["matched"], "1")

    def test_plot_pairwise_spectra_smoke(self) -> None:
        try:
            import matplotlib  # noqa: F401
        except Exception:
            self.skipTest("matplotlib is not available")
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            left = root / "left.raw"
            right = root / "right.raw"
            write_raw(left, [1 + 0j, 0 + 1j, 0 + 0j, 0 + 0j], "left")
            write_raw(right, [2 + 0j, 0 + 2j, 0 + 0j, 0 + 0j], "right")
            detail = root / "pairwise_raw_comparison.csv"
            with detail.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=[
                        "left_arm_id", "right_arm_id", "pair_id", "series", "index", "variant",
                        "left_raw", "right_raw", "left_points", "right_points",
                        "left_deltat", "right_deltat", "left_hzpppm", "right_hzpppm",
                        "comparison_relative_residual_after_scale", "comparison_complex_correlation",
                    ],
                )
                writer.writeheader()
                writer.writerow({
                    "left_arm_id": "dicom-none",
                    "right_arm_id": "scanner-none",
                    "pair_id": "dicom-none__vs__scanner-none",
                    "series": "S",
                    "index": "1",
                    "variant": "off",
                    "left_raw": str(left),
                    "right_raw": str(right),
                    "left_points": "4",
                    "right_points": "4",
                    "left_deltat": "0.001",
                    "right_deltat": "0.001",
                    "left_hzpppm": "100",
                    "right_hzpppm": "100",
                    "comparison_relative_residual_after_scale": "0.0",
                    "comparison_complex_correlation": "1.0",
                })
            out = plot_pairwise_spectra(detail, root / "plots")
            self.assertTrue((out / "plot_manifest.csv").is_file())
            self.assertTrue(any(out.rglob("*.png")))

    def test_compare_raw_sources_includes_comparison_grid_metrics_for_dicom(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive_root = root / "archive"
            raw_root = root / "raw"
            control_root = archive_root / "control"
            generated = root / "generated" / "E1" / "SEQ" / "0000_A" / "off"
            control_root.mkdir(parents=True)
            raw_root.mkdir()
            generated.mkdir(parents=True)
            with (archive_root / "LCM_OFF_ALL.csv").open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["Row", "Cr", "GABA", "Gln", "Glu", "NAA"])
                writer.writeheader()
                writer.writerow({"Row": "E1-01-EDIT", "Cr": 1, "GABA": 1, "Gln": 0, "Glu": 0, "NAA": 1})
            with (archive_root / "LCM_DIFF_ALL.csv").open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["Row", "Cr", "GABA", "Gln", "Glu", "NAA"])
                writer.writeheader()
            write_raw(raw_root / "E1-01.raw", [1 + 0j, 0 + 0j, 0 + 0j, 0 + 0j], "archive")
            (control_root / "E1-01-EDIT-OFF.control").write_text(
                "$LCMODL\n"
                "nunfil=4\n"
                "deltat=0.001\n"
                "hzpppm=100\n"
                "FILRAW='E1-01.raw'\n"
                "$END\n"
            )
            write_raw(generated / "data.raw", [2 + 0j] + [0 + 0j] * 7, "generated")
            (generated / "meta.json").write_text(json.dumps({
                "series": "E1",
                "index": 0,
                "variant": "off",
                "source": "dicom",
                "nunfil": 8,
                "deltat": 0.0005,
                "hzpppm": 100.0,
            }))
            out = compare_raw_sources(archive_root, raw_root, root / "generated", root / "out")
            with (out / "raw_source_comparison.csv").open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(rows[0]["generated_source"], "dicom")
            self.assertIn("comparison_relative_residual_after_scale", rows[0])
            self.assertAlmostEqual(float(rows[0]["comparison_complex_correlation"]), 1.0)

    def test_compare_raw_sources_uses_archive_series_alias(self) -> None:
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            archive_root = root / "archive"
            raw_root = root / "raw"
            control_root = archive_root / "control"
            generated = root / "generated" / "E6" / "SEQ" / "0000_A" / "off"
            control_root.mkdir(parents=True)
            raw_root.mkdir()
            generated.mkdir(parents=True)
            with (archive_root / "LCM_OFF_ALL.csv").open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["Row", "Cr", "GABA", "Gln", "Glu", "NAA"])
                writer.writeheader()
                writer.writerow({"Row": "E6a-01-EDIT", "Cr": 1, "GABA": 1, "Gln": 0, "Glu": 0, "NAA": 1})
            with (archive_root / "LCM_DIFF_ALL.csv").open("w", newline="") as handle:
                writer = csv.DictWriter(handle, fieldnames=["Row", "Cr", "GABA", "Gln", "Glu", "NAA"])
                writer.writeheader()
            write_raw(raw_root / "E6a-01.raw", [1 + 0j, 0 + 0j, 0 + 0j, 0 + 0j], "archive")
            (control_root / "E6a-01-EDIT-OFF.control").write_text(
                "$LCMODL\nnunfil=4\ndeltat=0.001\nhzpppm=100\nFILRAW='E6a-01.raw'\n$END\n"
            )
            write_raw(generated / "data.raw", [1 + 0j, 0 + 0j, 0 + 0j, 0 + 0j], "generated")
            (generated / "meta.json").write_text(json.dumps({
                "series": "E6",
                "index": 0,
                "variant": "off",
                "source": "scanner_dat",
                "nunfil": 4,
                "deltat": 0.001,
                "hzpppm": 100.0,
            }))
            out = compare_raw_sources(
                archive_root,
                raw_root,
                root / "generated",
                root / "out",
                series_aliases={"E6": "E6a"},
            )
            with (out / "raw_source_comparison.csv").open(newline="") as handle:
                rows = list(csv.DictReader(handle))
            self.assertEqual(len(rows), 1)
            self.assertEqual(rows[0]["series"], "E6")
            self.assertEqual(rows[0]["archive_series"], "E6a")

    def test_combine_coils_phasecor_per_acquisition(self) -> None:
        import numpy as np

        from mrs_megapress_lcmodel.scanner_dat import (
            combine_coils_phasecor,
            combine_coils_phasecor_per_acquisition,
        )

        off = np.array([[1 + 0j, 0 + 0j]], dtype=np.complex128)[:, :, None]
        on = np.array([[0 + 0j, -1 + 0j]], dtype=np.complex128)[:, :, None]
        data = np.concatenate([off, on], axis=2)
        pc_off = np.array([[1 + 0j, 1 + 0j]], dtype=np.complex128)[:, :, None]
        pc_on = np.array([[1 + 0j, -1 + 0j]], dtype=np.complex128)[:, :, None]
        phasecor = np.concatenate([pc_off, pc_on], axis=2)
        global_combined = combine_coils_phasecor(data, phasecor)
        per_acq = combine_coils_phasecor_per_acquisition(data, phasecor)
        self.assertEqual(global_combined.shape, (1, 2))
        self.assertEqual(per_acq.shape, (1, 2))
        self.assertAlmostEqual(float(np.abs(global_combined[0, 0])), 1.0, places=6)
        self.assertAlmostEqual(float(np.abs(global_combined[0, 1])), 0.0, places=6)
        self.assertGreater(float(np.abs(per_acq[0, 1])), 0.5)

    def test_lwfit_eja_skips_mismatched_phasecor_acquisitions(self) -> None:
        import numpy as np
        from unittest.mock import patch

        from mrs_megapress_lcmodel.scanner_dat import convert_edit_dat
        from mrs_megapress_lcmodel.series_info import resolve_stage1_config

        edit = np.ones((4, 2, 3), dtype=np.complex128)
        phasecor = np.ones((4, 2, 1), dtype=np.complex128)
        counters = {
            "Eco": np.array([1, 0, 1], dtype=int),
        }
        metadata = {
            "deltat": 0.001,
            "hzpppm": 3.0,
            "sequence": "",
            "acquired_points": 4,
            "exported_points": 4,
            "coils": 2,
            "acquisitions": 3,
            "nonfinite_values_replaced": 0,
            "_counters": counters,
            "_auxiliary": {"phasecor": phasecor},
        }

        def fake_read_twix_data(*_args, **_kwargs):
            return edit.copy(), dict(metadata)

        stage1 = resolve_stage1_config("phasecor-eco-paired")
        with patch("mrs_megapress_lcmodel.scanner_dat.read_twix_data", side_effect=fake_read_twix_data):
            _, meta = convert_edit_dat(
                Path("edit.dat"),
                None,
                preprocess="none",
                stage1=stage1,
            )
        self.assertEqual(meta["coil_combine_phasecor_mode"], "acquisition_count_mismatch")
        self.assertEqual(meta["coil_weight_source"], "svd")

    def test_archive_row_parts_supports_suffix_series_ids(self) -> None:
        from mrs_megapress_lcmodel.concentrations import archive_row_parts

        self.assertEqual(archive_row_parts("E6a-01-EDIT"), ("E6a", 0))

    def test_load_series_info_archive_series_id(self) -> None:
        from mrs_megapress_lcmodel.series_info import load_series_info, write_series_info_json

        with tempfile.TemporaryDirectory() as tmp:
            series = Path(tmp) / "E6"
            (series / "MEGA_Combi_WS_ON" / "sample").mkdir(parents=True)
            write_series_info_json(
                series,
                dicom_folder="MEGA_Combi_WS_ON",
                sequence_family="eja_mpress",
                stage1_profile="phasecor-eco-paired",
                archive_series_id="E6a",
                overwrite=True,
            )
            info = load_series_info(series, validate=False)
            self.assertEqual(info.resolved_archive_series_id, "E6a")

    def test_quant_config_round_trip_and_stage2_migration(self) -> None:
        from mrs_megapress_lcmodel.series_info import (
            QuantSourceConfig,
            QuantVariantConfig,
            load_series_info,
            preprocess_for_source,
            write_series_info_json,
        )

        with tempfile.TemporaryDirectory() as tmp:
            series = Path(tmp) / "E6"
            (series / "MEGA_Combi_WS_ON" / "sample").mkdir(parents=True)
            write_series_info_json(
                series,
                dicom_folder="MEGA_Combi_WS_ON",
                sequence_family="eja_mpress",
                stage1_profile="phasecor-eco-paired",
                stage2_default="dat-b0-correct",
                overwrite=True,
            )
            migrated = load_series_info(series, validate=False)
            self.assertEqual(preprocess_for_source(migrated, "scanner_dat", "diff"), "dat-b0-correct")

            write_series_info_json(
                series,
                dicom_folder="MEGA_Combi_WS_ON",
                sequence_family="eja_mpress",
                stage1_profile="phasecor-eco-paired",
                quant_config={
                    "diff": QuantVariantConfig(
                        dicom=QuantSourceConfig(
                            preprocess_profile="none",
                            arm_id="dicom-none",
                            mae=0.19,
                        ),
                        scanner_dat=QuantSourceConfig(
                            preprocess_profile="dat-b0-correct",
                            arm_id="scanner-dat-b0-correct",
                            mae=0.29,
                        ),
                    ),
                },
                overwrite=True,
            )
            info = load_series_info(series, validate=False)
            payload = json.loads((series / "info.json").read_text())
            self.assertEqual(payload["quant_config"]["diff"]["dicom"]["preprocess_profile"], "none")
            self.assertEqual(preprocess_for_source(info, "dicom", "diff"), "none")
            self.assertEqual(preprocess_for_source(info, "scanner_dat", "diff"), "dat-b0-correct")
            self.assertEqual(payload["stage2_default"], "dat-b0-correct")

    def test_select_quant_winners_per_source(self) -> None:
        from mrs_megapress_lcmodel.quant_selection import select_quant_winners

        summary_rows = [
            {
                "aggregation": "series",
                "series": "E6",
                "variant": "diff",
                "input_source": "dicom",
                "arm_id": "dicom-none",
                "preprocess_profile": "none",
                "mae": "0.19",
                "matched_spectra": "10",
                "run_id": "test",
            },
            {
                "aggregation": "series",
                "series": "E6",
                "variant": "diff",
                "input_source": "dicom",
                "arm_id": "dicom-b0-correct",
                "preprocess_profile": "b0-correct",
                "mae": "0.25",
                "matched_spectra": "10",
                "run_id": "test",
            },
            {
                "aggregation": "series",
                "series": "E6",
                "variant": "diff",
                "input_source": "scanner_dat",
                "arm_id": "scanner-dat-b0-correct",
                "preprocess_profile": "dat-b0-correct",
                "mae": "0.29",
                "matched_spectra": "10",
                "run_id": "test",
            },
        ]
        detail_rows, winners = select_quant_winners(summary_rows)
        self.assertEqual(winners["E6"]["diff"]["dicom"].preprocess_profile, "none")
        self.assertEqual(winners["E6"]["diff"]["scanner_dat"].preprocess_profile, "dat-b0-correct")
        winner_rows = [row for row in detail_rows if row.get("is_winner")]
        self.assertEqual(len(winner_rows), 2)

    def test_benchmark_quant_grid_arms_includes_all_sources(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import benchmark_quant_grid_arms

        arms = benchmark_quant_grid_arms(
            scanner_profiles=("none", "dat-b0-correct"),
            dicom_profiles=("none", "b0-correct"),
            include_archive=True,
        )
        arm_ids = {arm.arm_id for arm in arms}
        self.assertIn("archived-raw", arm_ids)
        self.assertIn("dicom-none", arm_ids)
        self.assertIn("dicom-b0-correct", arm_ids)
        self.assertIn("scanner-none", arm_ids)
        self.assertIn("scanner-dat-b0-correct", arm_ids)

    def test_load_sample_spectra_accepts_lowercase_dcm(self) -> None:
        from mrs_megapress_lcmodel.dicom_raw import DicomSpectrum

        with tempfile.TemporaryDirectory() as tmp:
            sample = Path(tmp)
            (sample / "MP_EDIT_OFF.dcm").write_text("off")
            (sample / "MP_EDIT_ON.dcm").write_text("on")

            def fake_load(path: Path) -> DicomSpectrum:
                acquisition = "edit_off" if "OFF" in path.name.upper() else "edit_on"
                return DicomSpectrum(
                    id=path.stem,
                    acquisition=acquisition,
                    fid=np.array([1 + 0j, 0 + 0j]),
                    sample_rate=2000.0,
                    omega=123.0,
                )

            with patch("mrs_megapress_lcmodel.dicom_raw.load_dicom_spectrum", side_effect=fake_load):
                spectra = load_sample_spectra(sample)

        self.assertIn("edit_off", spectra)
        self.assertIn("edit_on", spectra)

    def test_compare_archive_raw_matrix_skips_when_archive_inputs_missing(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import BenchmarkArm, compare_archive_raw_matrix

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = compare_archive_raw_matrix(
                root / "archive",
                root / "archive" / "raw",
                root / "run",
                root / "out",
                [BenchmarkArm("dicom-none", "dicom", "none")],
            )
            summary = (out / "archive_raw_fidelity_summary.csv").read_text()
            by_series = (out / "archive_raw_fidelity_by_series.csv").read_text()

        self.assertIn("arm_id,input_source,preprocess_profile", summary)
        self.assertIn("arm_id,input_source,preprocess_profile", by_series)

    def test_expand_phasecor_to_edit_acquisitions_broadcasts_set_blocks(self) -> None:
        from mrs_megapress_lcmodel.scanner_dat import (
            combine_coils_phasecor_per_acquisition,
            expand_phasecor_to_edit_acquisitions,
        )

        phasecor = np.stack(
            [
                np.full((4, 2), 1.0 + 0.0j, dtype=np.complex128),
                np.full((4, 2), 0.0 + 1.0j, dtype=np.complex128),
            ],
            axis=2,
        )
        edit = np.ones((4, 2, 4), dtype=np.complex128)
        counters = {"Set": np.array([0, 0, 1, 1], dtype=int)}
        expanded = expand_phasecor_to_edit_acquisitions(
            phasecor,
            counters,
            n_edit_acquisitions=4,
        )
        self.assertIsNotNone(expanded)
        assert expanded is not None
        self.assertEqual(expanded.shape[2], 4)
        self.assertTrue(np.allclose(expanded[:, :, 0], expanded[:, :, 1]))
        self.assertTrue(np.allclose(expanded[:, :, 2], expanded[:, :, 3]))
        self.assertFalse(np.allclose(expanded[:, :, 0], expanded[:, :, 2]))

    def test_lwfit_eja_uses_phasecor_broadcast_when_set_blocks_match(self) -> None:
        from unittest.mock import patch

        from mrs_megapress_lcmodel.scanner_dat import convert_edit_dat
        from mrs_megapress_lcmodel.series_info import resolve_stage1_config

        edit = np.ones((4, 2, 4), dtype=np.complex128)
        phasecor = np.ones((4, 2, 2), dtype=np.complex128)
        counters = {
            "Eco": np.array([1, 0, 1, 0], dtype=int),
            "Set": np.array([0, 0, 1, 1], dtype=int),
        }
        metadata = {
            "deltat": 0.001,
            "hzpppm": 3.0,
            "sequence": "",
            "acquired_points": 4,
            "exported_points": 4,
            "coils": 2,
            "acquisitions": 4,
            "nonfinite_values_replaced": 0,
            "_counters": counters,
            "_auxiliary": {"phasecor": phasecor},
        }

        def fake_read_twix_data(*_args, **_kwargs):
            return edit.copy(), dict(metadata)

        stage1 = resolve_stage1_config("phasecor-eco-paired")
        with patch("mrs_megapress_lcmodel.scanner_dat.read_twix_data", side_effect=fake_read_twix_data):
            _, meta = convert_edit_dat(
                Path("edit.dat"),
                None,
                preprocess="none",
                stage1=stage1,
            )
        self.assertEqual(meta["coil_combine_phasecor_mode"], "broadcast_set")
        self.assertEqual(meta["coil_weight_source"], "phasecor_pointwise")

    def test_archive_prediction_rows_map_archive_alias_to_benchmark_series(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import BenchmarkArm, _archive_prediction_rows
        from mrs_megapress_lcmodel.series_info import write_series_info_json

        with tempfile.TemporaryDirectory() as tmp:
            benchmark_root = Path(tmp) / "benchmark"
            series = benchmark_root / "E6"
            (series / "MEGA_Combi_WS_ON" / "sample").mkdir(parents=True)
            (series / "concentrations.json").write_text(json.dumps({"sample": {"gaba": 1.0}}))
            write_series_info_json(
                series,
                dicom_folder="MEGA_Combi_WS_ON",
                sequence_family="eja_mpress",
                stage1_profile="phasecor-eco-paired",
                archive_series_id="E6a",
                overwrite=True,
            )
            long_csv = Path(tmp) / "long.csv"
            with long_csv.open("w", newline="") as handle:
                writer = csv.DictWriter(
                    handle,
                    fieldnames=["id", "variant", "metabolite", "lcmodel_concentration", "sd_percent"],
                )
                writer.writeheader()
                writer.writerow({
                    "id": "E6a-01",
                    "variant": "diff",
                    "metabolite": "GABA",
                    "lcmodel_concentration": "1.1",
                    "sd_percent": "10",
                })
            arm = BenchmarkArm("archived-raw", "archived_raw", "archived")
            rows = _archive_prediction_rows(long_csv, arm, benchmark_root)
            self.assertEqual(rows[0]["series"], "E6")
            self.assertEqual(rows[0]["archive_row"], "E6a-01")

    def test_merge_stage1_variant_overrides_selected_fields(self) -> None:
        from mrs_megapress_lcmodel.stage1_grid import merge_stage1_variant
        from mrs_megapress_lcmodel.series_info import resolve_stage1_config

        base = resolve_stage1_config("phasecor-eco-paired")
        merged = merge_stage1_variant(base, {"raw_scale": 3e8, "coil_combine": "svd"})
        self.assertEqual(merged.raw_scale, 3e8)
        self.assertEqual(merged.coil_combine, "svd")
        self.assertEqual(merged.profile, "phasecor-eco-paired")

    def test_hlsvd_water_removal_suppresses_water_keeps_metabolites(self) -> None:
        from mrs_megapress_lcmodel.preprocess import hlsvd_water_removal, ppm_axis

        n, dwell, hzpppm = 1024, 5e-4, 123.2
        t = np.arange(n) * dwell

        def peak(ppm, amp, lw):
            freq = (4.7 - ppm) * hzpppm
            return amp * np.exp(2j * np.pi * freq * t) * np.exp(-t * lw)

        fid = peak(4.7, 50.0, 8.0) + peak(2.01, 1.0, 3.0) + peak(3.03, 0.8, 3.0)
        clean, removed = hlsvd_water_removal(fid, dwell, hzpppm)
        self.assertGreaterEqual(removed, 1)

        def band_peak(signal, lo, hi):
            spec = np.fft.fftshift(np.fft.fft(signal))
            ppm = ppm_axis(n, dwell, hzpppm)
            mask = (ppm >= lo) & (ppm <= hi)
            return float(np.max(np.abs(spec[mask])))

        # Water suppressed by >95%, NAA retained within 25%.
        self.assertLess(band_peak(clean, 4.4, 5.0), 0.05 * band_peak(fid, 4.4, 5.0))
        self.assertGreater(band_peak(clean, 1.9, 2.1), 0.75 * band_peak(fid, 1.9, 2.1))

    def test_stage1_grid_ranks_off_and_diff_separately(self) -> None:
        from mrs_megapress_lcmodel.stage1_grid import rank_stage1_grid_rows

        rows = [
            {"series": "E6", "variant_id": "a", "off_mae": 0.55, "diff_mae": 0.33},
            {"series": "E6", "variant_id": "b", "off_mae": 0.50, "diff_mae": 0.40},
            {"series": "E6", "variant_id": "c", "off_mae": float("nan"), "diff_mae": 0.20},
        ]
        ranked = {row["variant_id"]: row for row in rank_stage1_grid_rows(rows)}
        # b wins OFF, c wins DIFF, a wins the combined (both finite, lowest mean).
        self.assertEqual(ranked["b"]["off_is_winner"], 1)
        self.assertEqual(ranked["c"]["diff_is_winner"], 1)
        self.assertEqual(ranked["a"]["is_winner"], 1)
        # c produced no OFF data, so it can never win the combined (applicable) ranking.
        self.assertEqual(ranked["c"]["is_winner"], 0)

    def test_write_control_water_scaling(self) -> None:
        from mrs_megapress_lcmodel.controls import write_control, write_water_raw

        with tempfile.TemporaryDirectory() as tmp:
            ctrl = Path(tmp) / "control.file"
            # without water reference: no water-scaling lines
            write_control(ctrl, Path("basis.basis"), 1024, 5e-4, 123.2, "", "megapress-fit-phase", "off")
            text = ctrl.read_text()
            self.assertNotIn("dows=T", text)
            self.assertNotIn("filh2o", text)
            # with water reference: water-scaling enabled
            write_control(ctrl, Path("basis.basis"), 1024, 5e-4, 123.2, "", "megapress-fit-phase", "off",
                          water_reference=True)
            text = ctrl.read_text()
            self.assertIn("dows=T", text)
            self.assertIn("filh2o='data.h2o'", text)
            self.assertIn("wconc=", text)
            # water RAW writer produces the same 2-column format as the metabolite RAW
            h2o = Path(tmp) / "data.h2o"
            write_water_raw(h2o, [complex(1.0, 0.5), complex(2.0, -1.0)], "water")
            body = [ln for ln in h2o.read_text().splitlines()
                    if ln.strip() and not ln.strip().startswith("$") and "=" not in ln]
            self.assertEqual(len(body), 2)

    def test_flat_dat_edit_files_sorted_by_sample_number(self) -> None:
        from mrs_megapress_lcmodel.inventory import _dat_sample_sort_key

        # Files acquired in reverse sample order (GEL10 has the lowest MID) must sort
        # back into sample order GEL00..GEL10 so they pair with GEL00..GEL10 concentrations.
        # (E15 .dat labels are now 0-indexed to match the concentration/DICOM scheme.)
        names = [
            "meas_MID00112_FID19635_eja_svs_mpress_GEL10.dat",
            "meas_MID00134_FID19657_eja_svs_mpress_GEL00.dat",
            "meas_MID00122_FID19645_eja_svs_mpress_GEL06.dat",
        ]
        ordered = sorted((Path(n) for n in names), key=_dat_sample_sort_key)
        self.assertEqual([p.name.split("_")[-1] for p in ordered], ["GEL00.dat", "GEL06.dat", "GEL10.dat"])
        # A file with no sample number (leading acquisition) sorts first, not by its FID.
        mixed = [Path("meas_MID00010_FID99999_svs_mpress.dat"), Path("meas_MID00011_FID10001_svs_gaba_2ml.dat")]
        self.assertEqual([p.name for p in sorted(mixed, key=_dat_sample_sort_key)][0], "meas_MID00010_FID99999_svs_mpress.dat")

    def test_paired_difference_cancels_common_singlet(self) -> None:
        from mrs_megapress_lcmodel.preprocess import process_paired_difference, ppm_axis

        n, dwell, hzpppm = 1024, 5e-4, 123.2
        t = np.arange(n) * dwell
        rng = np.random.default_rng(0)

        def peak(ppm, amp, lw):
            freq = (4.7 - ppm) * hzpppm
            return amp * np.exp(2j * np.pi * freq * t) * np.exp(-t * lw)

        n_pairs = 16
        off_cols, on_cols = [], []
        for _ in range(n_pairs):
            drift = rng.normal(0, 3.0)  # Hz frequency drift, correlated within a pair
            base = peak(3.0, 1.0, 5) + peak(2.0, 1.2, 5)  # Cr(3.0) + NAA(2.0)
            base = base * np.exp(2j * np.pi * drift * t)
            noise = 0.01 * (rng.standard_normal(n) + 1j * rng.standard_normal(n))
            off_cols.append(base + noise)
            # ON: same singlets + small GABA at 3.0, plus a fixed ON/OFF miscalibration
            on = (base + peak(3.0, 0.15, 6)) * np.exp(2j * np.pi * 4.0 * t)  # 4 Hz ON-OFF offset
            on_cols.append(on + 0.01 * (rng.standard_normal(n) + 1j * rng.standard_normal(n)))
        off = np.column_stack(off_cols)
        on = np.column_stack(on_cols)

        def cr_over_off(diff):
            spec_d = np.fft.fftshift(np.fft.fft(diff))
            spec_o = np.fft.fftshift(np.fft.fft(off.mean(axis=1)))
            ppm = ppm_axis(n, dwell, hzpppm)
            m = (ppm >= 2.9) & (ppm <= 3.1)
            return float(np.max(np.abs(spec_d[m])) / np.max(np.abs(spec_o[m])))

        naive = on.mean(axis=1) - off.mean(axis=1)
        spectra, diag = process_paired_difference(off, on, dwell, hzpppm)
        self.assertTrue(diag["preprocess_paired_difference"])
        # Pair-preserving alignment cancels the 3.0 ppm singlet far better than naive subtraction.
        self.assertLess(cr_over_off(spectra["diff"]), 0.5 * cr_over_off(naive))

    def test_spectral_register_recovers_known_shift(self) -> None:
        from mrs_megapress_lcmodel.preprocess import spectral_register, apply_frequency_phase

        n, dwell, hzpppm = 512, 5e-4, 123.2
        t = np.arange(n) * dwell
        freq = (4.7 - 3.0) * hzpppm
        target = np.exp(2j * np.pi * freq * t) * np.exp(-t * 5)
        shifted = apply_frequency_phase(target, dwell, 6.0, 0.0)  # +6 Hz off
        aligned, shift, _phase = spectral_register(shifted, target, dwell, hzpppm)
        self.assertAlmostEqual(shift, -6.0, delta=0.5)
        self.assertGreater(
            float(np.abs(np.vdot(aligned, target)) / (np.linalg.norm(aligned) * np.linalg.norm(target))),
            0.99,
        )

    def test_per_metabolite_metrics_all_metabolites(self) -> None:
        from mrs_megapress_lcmodel.compare import per_metabolite_metrics_from_long

        with tempfile.TemporaryDirectory() as tmp:
            long_csv = Path(tmp) / "long.csv"
            fieldnames = ["series", "variant", "index", "metabolite",
                          "lcmodel_concentration", "sd_percent", "ratio_cr", "ground_truth"]
            rows = [
                # DIFF: GABA varies with truth (should give high r); NAA is the reference.
                ("E1", "diff", 0, "GABA", 1.0, 5, 0, 1.0), ("E1", "diff", 0, "NAA", 10.0, 2, 0, 10.0),
                ("E1", "diff", 1, "GABA", 2.0, 5, 0, 2.0), ("E1", "diff", 1, "NAA", 10.0, 2, 0, 10.0),
                ("E1", "diff", 2, "GABA", 3.0, 5, 0, 3.0), ("E1", "diff", 2, "NAA", 10.0, 2, 0, 10.0),
            ]
            with long_csv.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(fieldnames)
                for r in rows:
                    writer.writerow(r)
            by = {(r["series"], r["variant"], r["metabolite"]): r
                  for r in per_metabolite_metrics_from_long(long_csv)}
            gaba = by[("E1", "diff", "GABA")]
            self.assertEqual(gaba["truth_varies"], 1)
            self.assertGreater(gaba["pearson_r"], 0.99)
            self.assertAlmostEqual(gaba["measured_fraction"], 1.0)
            self.assertAlmostEqual(gaba["reference_ratio_mae"], 0.0, places=6)

    def test_secondary_metrics_sd_gate_and_reference_ratio(self) -> None:
        from mrs_megapress_lcmodel.compare import secondary_metrics_from_long

        with tempfile.TemporaryDirectory() as tmp:
            long_csv = Path(tmp) / "long.csv"
            fieldnames = ["series", "variant", "index", "metabolite",
                          "lcmodel_concentration", "sd_percent", "ratio_cr", "ground_truth"]
            rows = [
                # index 0: GABA well measured (sd 8), NAA reference present
                ("E6", "diff", 0, "GABA", 2.0, 8, 0.1, 2.05),
                ("E6", "diff", 0, "NAA", 15.0, 2, 1.0, 15.0),
                # index 1: GABA fit failed (sd 999) -> gated out
                ("E6", "diff", 1, "GABA", 0.0, 999, 0.0, 3.06),
                ("E6", "diff", 1, "NAA", 15.0, 2, 1.0, 15.0),
            ]
            with long_csv.open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(fieldnames)
                for r in rows:
                    writer.writerow(r)
            summary = {(row["series"], row["variant"]): row
                       for row in secondary_metrics_from_long(long_csv, sd_gate=50)}
            row = summary[("E6", "diff")]
            self.assertEqual(row["reference_metabolite"], "NAA")
            self.assertEqual(row["gaba_truth_spectra"], 2)
            self.assertEqual(row["gaba_measured_spectra"], 1)  # sd 999 gated out
            self.assertAlmostEqual(row["gaba_measured_fraction"], 0.5)
            # reference-ratio error for the measured spectrum: |2/15 - 2.05/15|
            self.assertAlmostEqual(row["gaba_reference_ratio_mae"], abs(2.0 / 15.0 - 2.05 / 15.0), places=6)


class BigGabaTests(unittest.TestCase):
    def test_file_indexing_siemens_and_philips(self):
        from mrs_megapress_lcmodel.biggaba import _index_subject_files

        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            for name in (
                "S09_GABA_68.dat", "S09_GABA_80.dat",
                "S09_GABA_68_H2O.dat", "S09_GABA_80_H2O.dat",
                "S12_GABA_68_act.sdat", "S12_GABA_68_ref.spar",
                "unrelated.txt",
            ):
                (d / name).write_text("x")
            files = _index_subject_files(d)
            self.assertIn("68", files)
            self.assertIn("80_h2o", files)
            self.assertIn("68_act_sdat", files)
            self.assertIn("68_ref_spar", files)
            self.assertNotIn("unrelated", files)

    def test_mega_condition_selects_the_acquisition(self):
        from mrs_megapress_lcmodel.biggaba import (
            BigGabaSubject, reconstruct_ge_subject, reconstruct_philips_subject,
            reconstruct_siemens_subject,
        )

        for vendor, reconstruct, missing in (
            ("Siemens", reconstruct_siemens_subject, "'80'"),
            ("Philips", reconstruct_philips_subject, "'80_act_sdat'"),
            ("GE", reconstruct_ge_subject, "'80_7'"),
        ):
            subject = BigGabaSubject(vendor=vendor, site="X1_MP", subject="S01", directory=Path("."))
            with self.assertRaisesRegex(RuntimeError, missing):
                reconstruct(subject, condition="80")
            with self.assertRaises(ValueError):
                reconstruct(subject, condition="70")

    def test_water_reference_ratio_and_water_te(self):
        from mrs_megapress_lcmodel.biggaba import (
            WATER_REFERENCE_MIN_RATIO,
            _water_reference_ratio,
            tissue_water_scaling,
        )

        metab = np.full((4, 2, 3), 1e-4 + 0j)
        self.assertGreaterEqual(_water_reference_ratio(np.full((4, 2, 2), 1e-2), metab), WATER_REFERENCE_MIN_RATIO)
        self.assertLess(_water_reference_ratio(np.full((4, 2, 2), 1.5e-4), metab), WATER_REFERENCE_MIN_RATIO)
        same = tissue_water_scaling(0.5, 0.4, 0.1)
        self.assertEqual(tissue_water_scaling(0.5, 0.4, 0.1, te_water=0.068), same)
        longer = tissue_water_scaling(0.5, 0.4, 0.1, te_water=0.080)
        self.assertEqual((longer[0], longer[2]), (same[0], same[2]))
        self.assertLess(longer[1], same[1])

    def test_twix_edit_counter(self):
        from mrs_megapress_lcmodel.biggaba import _twix_edit_counter

        alternating = np.tile([0, 1], 4)
        self.assertEqual(_twix_edit_counter({"Eco": alternating, "Set": np.arange(8)}, 8), "Eco")
        self.assertEqual(_twix_edit_counter({"Eco": np.zeros(8), "Ide": alternating}, 8), "Ide")
        with self.assertRaises(RuntimeError):
            _twix_edit_counter({"Eco": np.zeros(8), "Ave": alternating}, 8)

    def test_philips_vax_float_roundtrip(self):
        from mrs_megapress_lcmodel.philips_sdat import vax_f_to_ieee

        def ieee_to_vax_f(vals):
            out = np.zeros((len(vals), 4), np.uint8)
            for i, v in enumerate(vals):
                if v == 0.0:
                    continue
                sign = 1 if v < 0 else 0
                m = abs(float(v))
                e = int(np.floor(np.log2(m))) + 1  # signif = m/2^e in [0.5, 1)
                frac = int(round((m / 2.0 ** e - 0.5) * 2 ** 24))
                expo = e + 128
                w0 = (sign << 15) | ((expo & 0xFF) << 7) | ((frac >> 16) & 0x7F)
                w1 = frac & 0xFFFF
                out[i] = [w0 & 0xFF, (w0 >> 8) & 0xFF, w1 & 0xFF, (w1 >> 8) & 0xFF]
            return out.reshape(-1)

        vals = np.array([1.0, 2.0, 3.0, -0.5, 1234.5, -6789.25, 0.0])
        decoded = vax_f_to_ieee(ieee_to_vax_f(vals))
        np.testing.assert_allclose(decoded, vals, rtol=1e-6, atol=1e-6)
        # Canonical VAX-F byte pattern for 1.0 is 0x80 0x40 0x00 0x00.
        self.assertAlmostEqual(vax_f_to_ieee(np.array([0x80, 0x40, 0, 0], np.uint8))[0], 1.0)

    def test_philips_load_condition_shape_and_meta(self):
        from mrs_megapress_lcmodel.philips_sdat import load_philips_condition

        def ieee_to_vax_f(vals):
            out = np.zeros((len(vals), 4), np.uint8)
            for i, v in enumerate(vals):
                if v == 0.0:
                    continue
                sign = 1 if v < 0 else 0
                m = abs(float(v))
                e = int(np.floor(np.log2(m))) + 1
                frac = int(round((m / 2.0 ** e - 0.5) * 2 ** 24))
                expo = e + 128
                w0 = (sign << 15) | ((expo & 0xFF) << 7) | ((frac >> 16) & 0x7F)
                w1 = frac & 0xFFFF
                out[i] = [w0 & 0xFF, (w0 >> 8) & 0xFF, w1 & 0xFF, (w1 >> 8) & 0xFF]
            return out.reshape(-1)

        with tempfile.TemporaryDirectory() as tmp:
            d = Path(tmp)
            samples, rows = 4, 3
            (d / "x_act.spar").write_text(
                "samples : {}\nrows : {}\nsample_frequency : 2000\n"
                "synthesizer_frequency : 127700000\necho_time : 68\n"
                "repetition_time : 2000\n".format(samples, rows)
            )
            # rows x samples complex, real/imag interleaved, VAX-F encoded.
            vals = np.arange(1, rows * samples * 2 + 1, dtype=float)
            (d / "x_act.sdat").write_bytes(ieee_to_vax_f(vals).tobytes())
            fids, meta = load_philips_condition(d / "x_act.sdat", d / "x_act.spar")
            self.assertEqual(fids.shape, (samples, rows))  # points-major
            self.assertAlmostEqual(meta["deltat"], 1.0 / 2000)
            self.assertAlmostEqual(meta["hzpppm"], 127.7)
            self.assertEqual(meta["te"], 68.0)

    def test_align_average_splits_edit_dimension(self):
        # A MEGA edit dimension: two interleaved sub-spectra that differ only in a
        # 3.0 ppm "GABA" peak (edit-ON) - Cr(3.03) present in both, NAA absent from
        # both here. Averaging WITHIN a sub-spectrum then differencing must recover
        # the edited peak; averaging ACROSS (all transients) cancels it.
        from mrs_megapress_lcmodel.biggaba import _align_average

        dwell, n = 5e-4, 512
        t = np.arange(n) * dwell
        hz = 123.25

        def peak(ppm_c, amp, decay=30.0):
            f = (4.7 - ppm_c) * hz
            return amp * np.exp(2j * np.pi * f * t) * np.exp(-t * decay)

        cr = peak(3.03, 1.0)
        gaba = peak(3.00, 0.5)
        rng = np.random.default_rng(0)
        # 20 transients per sub-spectrum, tiny per-transient phase jitter.
        off = np.stack([cr * np.exp(1j * rng.normal(0, 0.05)) for _ in range(20)], axis=1)
        on = np.stack([(cr + gaba) * np.exp(1j * rng.normal(0, 0.05)) for _ in range(20)], axis=1)
        off_avg, _ = _align_average(off, dwell)
        on_avg, _ = _align_average(on, dwell)
        ppm = 4.7 - np.fft.fftshift(np.fft.fftfreq(n, dwell)) / hz

        def band(fid, lo, hi):
            s = np.fft.fftshift(np.fft.fft(fid))
            m = (ppm >= lo) & (ppm <= hi)
            return float(np.abs(s[m]).max())

        diff = on_avg - off_avg
        # The 3.0 ppm edited peak survives the within-split difference...
        self.assertGreater(band(diff, 2.98, 3.02), 0.3 * band(on_avg, 2.98, 3.02))
        # ...but averaging all 40 transients together (across ON/OFF) keeps Cr strong.
        allavg, _ = _align_average(np.concatenate([off, on], axis=1), dwell)
        self.assertGreater(band(allavg, 3.01, 3.05), band(diff, 3.01, 3.05))

    def test_biggaba_reference_match(self):
        from mrs_megapress_lcmodel.biggaba import (biggaba_reference_match, BIGGABA_REFERENCE,
                                                   BIGGABA_MATCH_MIN_N)

        def rows_for(vendor, mean, n=12):
            spread = np.linspace(-0.01, 0.01, n)  # symmetric -> sample mean == mean
            return [{"vendor": vendor, "gaba_sd_percent": 10, "gaba_cr": mean + d} for d in spread]

        ref = BIGGABA_REFERENCE["gaba_cr"]
        # A uniform 2x global offset preserving the vendor PATTERN -> calibration
        # removes it, overall PASS, ~zero calibrated max-normalised MAE, factor ~0.5.
        scaled = []
        for v in ("Philips", "Siemens"):
            scaled += rows_for(v, 2.0 * ref[v]["mean"])
        report = biggaba_reference_match(scaled)
        self.assertTrue(report["overall_pass"])
        self.assertAlmostEqual(report["calibration_factor"], 0.5, places=1)
        self.assertLess(report["max_normalised_mae"], 0.05)

        # Break the PATTERN (not just the scale): one vendor moved off-trend must FAIL.
        broken = rows_for("Philips", 2.0 * ref["Philips"]["mean"]) + rows_for("Siemens", 0.05)
        self.assertFalse(biggaba_reference_match(broken)["overall_pass"])
        alone = [row for row in broken if row["vendor"] == "Siemens"]
        self.assertIsNone(biggaba_reference_match(alone)["overall_pass"])

        # A vendor with too few subjects is reported but NOT scored.
        few = rows_for("GE", ref["GE"]["mean"], n=BIGGABA_MATCH_MIN_N - 1) + \
            rows_for("Philips", ref["Philips"]["mean"])
        rep = biggaba_reference_match(few)
        verdict = {r["vendor"]: r["scored"] for r in rep["rows"]}
        self.assertFalse(verdict["GE"])
        self.assertTrue(verdict["Philips"])

    def test_ge_header_parse_and_resample(self):
        from mrs_megapress_lcmodel import ge_pfile

        # Synthesise a minimal rev-24 header with the fields the reader reads.
        buf = bytearray(200000)

        def put(offset, dtype, value):
            buf[offset:offset + np.dtype(dtype).itemsize] = np.array([value], dtype).tobytes()

        put(0, "<f4", 24.0)          # revision
        put(1468, "<i4", 157276)     # off_data
        put(70, "<i2", 1)            # nechoes
        put(72, "<i2", 2)            # navs / nex
        put(102, "<i2", 4096)        # da_xres
        put(104, "<i2", 169)         # da_yres
        put(82, "<i2", 4)            # point_size
        put(200, "<i2", 0)           # start_rcv
        put(202, "<i2", 31)          # stop_rcv -> 32 coils
        put(216, "<f4", 5000.0)      # user0 = spectral width
        put(232, "<f4", 320.0)       # user4 -> dataframes*nex
        put(292, "<f4", 8.0)         # user19 -> refframes
        put(424, "<i4", 1277704040)  # ps_mps_freq -> hzpppm 127.77
        hdr = ge_pfile.read_ge_header(np.frombuffer(bytes(buf), dtype=np.uint8))
        self.assertEqual(hdr["ncoils"], 32)
        self.assertEqual(hdr["npoints"], 4096)
        self.assertEqual(hdr["refframes"], 8)
        self.assertEqual(hdr["dataframes"], 160)  # 320 / nex(2)
        self.assertAlmostEqual(hdr["hzpppm"], 127.77, places=2)
        self.assertAlmostEqual(hdr["spectral_width"], 5000.0)
        # Rev-16 shares the same field offsets and is now supported (G6 site). A rev-16
        # header with the G6 geometry must parse, not be rejected.
        put(0, "<f4", 16.0)
        put(70, "<i2", 2)            # nechoes = 2 (repeat echoes)
        put(102, "<i2", 2048)        # da_xres
        put(202, "<i2", 7)           # stop_rcv -> 8 coils
        put(216, "<f4", 2000.0)      # user0 = spectral width
        hdr16 = ge_pfile.read_ge_header(np.frombuffer(bytes(buf), dtype=np.uint8))
        self.assertEqual(hdr16["revision"], 16.0)
        self.assertEqual(hdr16["ncoils"], 8)
        self.assertEqual(hdr16["nechoes"], 2)
        self.assertAlmostEqual(hdr16["spectral_width"], 2000.0)
        # A genuinely unsupported revision must be rejected, not silently mis-parsed.
        put(0, "<f4", 11.0)
        with self.assertRaises(ValueError):
            ge_pfile.read_ge_header(np.frombuffer(bytes(buf), dtype=np.uint8))

        # Resampling must preserve a peak's frequency (5000->2000 Hz, 4096->2048).
        n, dwell = 4096, 1.0 / 5000
        f0 = 300.0  # Hz, well within the +/-1000 Hz kept band
        fid = np.exp(2j * np.pi * f0 * np.arange(n) * dwell) * np.exp(-np.arange(n) * dwell * 5)
        rs = ge_pfile.resample_fid(fid, dwell, 5e-4, 2048)
        freq = np.fft.fftshift(np.fft.fftfreq(2048, 5e-4))
        peak_freq = freq[np.argmax(np.abs(np.fft.fftshift(np.fft.fft(rs))))]
        self.assertLess(abs(peak_freq - f0), 2.0)  # within one bin

    def test_published_basis_paths_are_portable(self):
        from mrs_megapress_lcmodel.release.publish_quant_results import _scrub_published_text

        for path in ("external/basis-dist/a.basis", "/srv/x/basis-dist/a.basis"):
            self.assertEqual(_scrub_published_text(f'"{path}"'), '"external/basis-dist/a.basis"')

    def test_ge_resample_exact_dwell_without_ringing(self):
        from mrs_megapress_lcmodel import ge_pfile

        def line(n, dwell):
            t = np.arange(n) * dwell
            return 50 * np.exp(-25 * t) + np.exp((2j * np.pi * 337.0 - 12) * t)

        out = ge_pfile.resample_fid(line(4096, 2e-4), 2e-4, 5e-4, 2048)
        true = line(2048, 5e-4)
        self.assertEqual(len(out), 2048)
        self.assertEqual(out[0], true[0])
        # The ringing after the strong start fades as 1/n.
        self.assertLess(np.abs(out - true)[100:].max(), 5e-3 * abs(true[0]))
        # Nothing of it wraps round to the end, where the acquisition or the padding ends.
        self.assertLess(np.abs(out[1600:]).max(), 1e-4 * abs(true[0]))
        with self.assertRaises(ValueError):
            ge_pfile.resample_fid(out, 5e-4, 2e-4, 2048)

    def test_ge_dual_echo_gather(self):
        # Faithful GELoad gather for dual-echo GE: storage is (coil, frame, point)
        # with echoes echo-major in the frame axis (echo0's nrows frames, then echo1's).
        # For each edit condition = one echo, the metabolite frames are gathered
        # echo-interleaved so 0::2/1::2 splits ON/OFF (= the two echoes).
        import tempfile
        from mrs_megapress_lcmodel import ge_pfile

        # Per echo: frame0 baseline, frame1 water ref, frames2-3 metab. noadd=0 case
        # (dataframes+refframes == nframes): dataframes=2, refframes=1, nframes=3.
        npts, coils, nechoes = 4, 1, 2
        nrows = 4                      # 1 baseline + 1 ref + 2 metab, per echo
        totalframes = nrows * nechoes  # 8
        off_data = 2000
        buf = bytearray(off_data + 2 * npts * totalframes * coils * 4)

        def put(offset, dtype, value):
            buf[offset:offset + np.dtype(dtype).itemsize] = np.array([value], dtype).tobytes()

        put(0, "<f4", 16.0); put(1468, "<i4", off_data)
        put(70, "<i2", nechoes); put(72, "<i2", 2)      # nechoes, nex
        put(74, "<i2", 3)                                # nframes = dataframes+refframes
        put(102, "<i2", npts); put(104, "<i2", nrows)   # da_xres, da_yres
        put(82, "<i2", 4)                                # point_size int32
        put(200, "<i2", 0); put(202, "<i2", coils - 1)  # 1 coil
        put(216, "<f4", 2000.0)                          # spectral width
        put(232, "<f4", 4.0); put(292, "<f4", 1.0)       # user4=4 (->2 dataframes), user19=1 refframe
        put(424, "<i4", 1277704040); put(1504, "<i4", 0)  # off_image=0 -> cv24=0 (no NFL)
        # Storage order (coil, frame, point, real/imag); tag real = frame*10 + point.
        # Global frame index folds the echo: 0-3 = echo0, 4-7 = echo1.
        ints = []
        for coil in range(coils):
            for frame in range(totalframes):
                for pt in range(npts):
                    ints += [frame * 10 + pt, 0]
        buf[off_data:off_data + len(ints) * 4] = np.array(ints, "<i4").tobytes()

        with tempfile.NamedTemporaryFile(suffix=".7") as tf:
            tf.write(bytes(buf)); tf.flush()
            metab, water, meta = ge_pfile.load_ge_condition(Path(tf.name))

        # metab gather order [e0m1, e1m1, e0m2, e1m2] = frames [2, 6, 3, 7]; conj keeps real.
        self.assertEqual(metab.shape, (npts, coils, nechoes * 2))
        self.assertEqual(list(metab[0, 0, :].real), [20, 60, 30, 70])
        # 0::2 = echo0 metabs [20,30]; 1::2 = echo1 metabs [60,70] -> ON/OFF = echo split.
        self.assertEqual(list(metab[0, 0, 0::2].real), [20, 30])
        self.assertEqual(list(metab[0, 0, 1::2].real), [60, 70])
        # water gather [e0ref, e1ref] = frames [1, 5].
        self.assertEqual(list(water[0, 0, :].real), [10, 50])
        self.assertEqual(meta["acquisitions"], 4)

    def test_ge_noadd_sign_flip(self):
        # When (dataframes+refframes) != nframes, GELoad applies a noadd phase-cycle
        # sign flip (-1)^(x1-1) across gathered frames. Verify the alternating sign.
        import tempfile
        from mrs_megapress_lcmodel import ge_pfile

        npts, coils, nechoes = 2, 1, 2
        nrows = 6                       # 1 base + 1 ref + 4 metab per echo
        totalframes = nrows * nechoes   # 12
        off_data = 2000
        buf = bytearray(off_data + 2 * npts * totalframes * coils * 4)

        def put(o, dt, v):
            buf[o:o + np.dtype(dt).itemsize] = np.array([v], dt).tobytes()

        put(0, "<f4", 24.0); put(1468, "<i4", off_data)
        put(70, "<i2", nechoes); put(72, "<i2", 2)      # nechoes, nex=2
        put(74, "<i2", 5)                                # nframes=5 != user4/nex(2)+user19(1) -> noadd
        put(102, "<i2", npts); put(104, "<i2", nrows)
        put(82, "<i2", 4)
        put(200, "<i2", 0); put(202, "<i2", 0)
        put(216, "<f4", 2000.0)
        put(232, "<f4", 4.0); put(292, "<f4", 1.0)       # user4=4/nex2=2 dataframes -> *nex=4; ref=5-4=1
        put(424, "<i4", 1277704040); put(1504, "<i4", 0)
        ints = []
        for frame in range(totalframes):
            for pt in range(npts):
                ints += [1, 0]                           # every real value = 1
        buf[off_data:off_data + len(ints) * 4] = np.array(ints, "<i4").tobytes()

        with tempfile.NamedTemporaryFile(suffix=".7") as tf:
            tf.write(bytes(buf)); tf.flush()
            metab, water, meta = ge_pfile.load_ge_condition(Path(tf.name))
        # noadd=1 branch: dataframes=4, refframes=1. Sign per dataframe x1: (-1)^(x1-1),
        # gathered echo-inner -> [+,+,-,-,+,+,-,-] for (x1=1,1,2,2,3,3,4,4).
        signs = list(np.sign(metab[0, 0, :].real).astype(int))
        self.assertEqual(signs, [1, 1, -1, -1, 1, 1, -1, -1])

    def test_ge_single_echo_sign_flip(self):
        # One echo and a frame for each excitation: 1 baseline, 2 water and 4 metabolite
        # frames, where the header counts 1 and 2 averages of nex=2.
        from mrs_megapress_lcmodel import ge_pfile

        signs, npts, off_data = [1, 1, -1, 1, -1, 1, -1], 2, 2000
        fields = {
            0: ("<f4", 24.0), 70: ("<i2", 1), 72: ("<i2", 2), 74: ("<i2", 6), 82: ("<i2", 4),
            102: ("<i2", npts), 104: ("<i2", 7), 216: ("<f4", 2000.0), 232: ("<f4", 4.0),
            292: ("<f4", 1.0), 424: ("<i4", 1277704040), 1468: ("<i4", off_data),
        }
        buf = bytearray(off_data)
        for offset, (dtype, value) in fields.items():
            buf[offset:offset + np.dtype(dtype).itemsize] = np.array([value], dtype).tobytes()
        values = [[s * (10 * i + p + 1), 0] for i, s in enumerate(signs) for p in range(npts)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "a.7"
            path.write_bytes(bytes(buf) + np.array(values, "<i4").tobytes())
            metab, water, _ = ge_pfile.load_ge_condition(path)
        self.assertEqual(list(water[0, 0].real), [11, 21])
        self.assertEqual(list(metab[0, 0].real), [31, 41, 51, 61])

    def test_philips_water_has_no_constant_phase(self):
        from mrs_megapress_lcmodel import biggaba, philips_sdat

        time = np.arange(64) * 5e-4
        water = np.exp(1j * (2.0 + 0.3 * np.sin(40 * time)) - 20 * time)
        rows = np.repeat(np.exp(-20 * time)[:, None], 4, axis=1).astype(complex)
        with (
            patch.object(philips_sdat, "load_philips_condition", return_value=(rows, {"deltat": 5e-4})),
            patch.object(philips_sdat, "read_spar", return_value={}),
            patch.object(philips_sdat, "read_sdat", return_value=water[None, :]),
        ):
            _, _, found, _ = biggaba._reconstruct_philips_pair(*[Path("x")] * 4)
        np.testing.assert_allclose(found, water * np.exp(-2.0j), atol=1e-12)

    def test_basis_resolution(self):
        from mrs_megapress_lcmodel.biggaba import biggaba_basis

        root = Path("/bases")
        self.assertEqual(
            biggaba_basis(root, "Siemens", "diff").name,
            "MEGAPRESS_difference_Siemens_3T_kasier.basis",
        )
        # Dataset spells Philips as "Phillips" on disk.
        self.assertEqual(
            biggaba_basis(root, "Philips", "off").name,
            "MEGAPRESS_edit_off_Phillips_3T.basis",
        )
        # Non-default tags (e.g. the Osprey-MM set) carry the tag on BOTH variants;
        # the default Kaiser edit-off basis stays unsuffixed.
        self.assertEqual(
            biggaba_basis(root, "Siemens", "diff", tag="osprey-mm").name,
            "MEGAPRESS_difference_Siemens_3T_osprey-mm.basis",
        )
        self.assertEqual(
            biggaba_basis(root, "Siemens", "off", tag="osprey-mm").name,
            "MEGAPRESS_edit_off_Siemens_3T_osprey-mm.basis",
        )
        # PRESS is unedited + vendor-agnostic: the one official LCModel provided 3T PRESS
        # TE35 basis, resolved from the sibling press/ sequence tree (basis root = megapress).
        for vendor in ("Siemens", "Philips", "GE"):
            press = biggaba_basis(Path("/bases/lcmodel/megapress"), vendor, "press")
            self.assertEqual(press.name, "press_te35_3t_v3.basis")
            self.assertEqual(press.parent, Path("/bases/lcmodel/press/3t"))

    def test_press_control_profile(self):
        # Short-TE PRESS control: standard fit range, LCModel default flexible baseline
        # (NO stiff MEGA dkntmn), in-vivo (no vitro), no mega-press sptype.
        opts = dict(control_options("press-biggaba", "press"))
        self.assertEqual(opts["ppmst"], 4.0)
        self.assertEqual(opts["ppmend"], 0.2)
        self.assertNotIn("dkntmn", opts)
        self.assertNotIn("vitro", opts)
        self.assertNotIn("sptype", opts)

    def test_orientation_detects_edit_on(self):
        from mrs_megapress_lcmodel.biggaba import _orient_edit_conditions

        dwell, hzpppm, n = 5e-4, 123.25, 2048
        ppm = np.linspace(4.7 - (1 / (dwell)) / 2 / hzpppm, 4.7 + (1 / dwell) / 2 / hzpppm, n)

        def fid_with_peaks(peaks):
            # Build a spectrum with absorptive peaks, inverse-FFT to a FID.
            spectrum = np.zeros(n, dtype=complex)
            axis = np.fft.fftshift(np.fft.fftfreq(n, d=dwell))
            ppm_axis_local = 4.7 - axis / hzpppm
            for centre, amp in peaks:
                spectrum += amp * np.exp(-((ppm_axis_local - centre) ** 2) / (2 * 0.02 ** 2))
            return np.fft.ifft(np.fft.ifftshift(spectrum))

        # OFF: NAA + Cr only. ON: adds an upright GABA peak at 3.0 ppm.
        off = fid_with_peaks([(2.01, 10.0), (3.02, 8.0)])
        on = fid_with_peaks([(2.01, 10.0), (3.02, 8.0), (3.0, 3.0)])
        a_is_on, metrics = _orient_edit_conditions(on, off, dwell, hzpppm)
        self.assertTrue(a_is_on)
        b_is_on, _ = _orient_edit_conditions(off, on, dwell, hzpppm)
        self.assertFalse(b_is_on)

    def test_sample_stats(self):
        from mrs_megapress_lcmodel.biggaba import _sample_stats

        stats = _sample_stats([1.0, 2.0, 3.0])
        self.assertEqual(stats["n"], 3)
        self.assertAlmostEqual(stats["mean"], 2.0)
        self.assertAlmostEqual(stats["std"], 1.0)
        self.assertAlmostEqual(stats["cv_percent"], 50.0)
        empty = _sample_stats([float("nan")])
        self.assertEqual(empty["n"], 0)

    def test_robust_stats_rejects_outliers(self):
        from mrs_megapress_lcmodel.biggaba import _robust_stats

        clean = [1.00, 1.02, 0.98, 1.01, 0.99, 1.00]
        base = _robust_stats(clean)
        self.assertEqual(base["n_outliers"], 0)
        self.assertAlmostEqual(base["median"], 1.005, places=2)
        # One wild value must be dropped by the MAD cut, so the median/CV stay tight
        # instead of being dragged out - the Siemens CV-inflation fix.
        contaminated = clean + [50.0]
        rob = _robust_stats(contaminated)
        self.assertEqual(rob["n_outliers"], 1)
        self.assertEqual(rob["n"], len(clean))
        self.assertLess(rob["cv_percent"], 5.0)
        # A plain mean/std would have been wrecked by the outlier.
        from mrs_megapress_lcmodel.biggaba import _sample_stats
        self.assertGreater(_sample_stats(contaminated)["cv_percent"], 100.0)
        # Too few points -> no rejection (MAD not estimable).
        self.assertEqual(_robust_stats([1.0, 9.0, 1.0])["n_outliers"], 0)

    def test_biggaba_water_calibration(self):
        from mrs_megapress_lcmodel.biggaba import biggaba_water_calibration, ACCEPTED_TISSUE_TCR

        rows = [
            {"vendor": "Philips", "cr_off": 600.0, "gaba_sd_percent": 10, "gaba_cr": 0.25},
            {"vendor": "Philips", "cr_off": 606.0, "gaba_sd_percent": 8, "gaba_cr": 0.25},
            {"vendor": "Siemens", "cr_off": 14.0, "gaba_sd_percent": 10, "gaba_cr": 0.12},
            {"vendor": "Siemens", "cr_off": 15.0, "gaba_sd_percent": 10, "gaba_cr": 0.12},
            {"vendor": "GE", "cr_off": 20.0, "gaba_sd_percent": 40, "gaba_cr": 0.15},  # bad CRLB
        ]
        cal = biggaba_water_calibration(rows)
        # Uses the RELATIVE QC (CRLB + GABA/Cr window), NOT the absolute cr_off gate - so
        # Philips (cr_off ~600, way outside 5-25) is calibrated, not dropped.
        self.assertAlmostEqual(cal["Philips"]["cr_off_median"], 603.0)
        self.assertAlmostEqual(cal["Philips"]["factor"], ACCEPTED_TISSUE_TCR / 603.0)
        self.assertAlmostEqual(cal["Siemens"]["factor"], ACCEPTED_TISSUE_TCR / 14.5)
        self.assertNotIn("GE", cal)  # only a bad-CRLB subject -> not calibrated
        # The factor maps each vendor's water-scaled tCr to the physiological ~8 mM.
        self.assertAlmostEqual(603.0 * cal["Philips"]["factor"], ACCEPTED_TISSUE_TCR)

    def test_biggaba_metabolite_relative_rows(self):
        from mrs_megapress_lcmodel.biggaba import (
            _biggaba_metabolite_relative_rows, BIGGABA_RELATIVE_ORDER, METAB_SD_CEILING,
        )

        def subj(vendor, naa_cr, naa_sd=3):
            metab = {d: {"cr": float("nan"), "naa": float("nan"), "sd": 999}
                     for d in BIGGABA_RELATIVE_ORDER}
            metab["NAA"] = {"cr": naa_cr, "naa": 1.0, "sd": naa_sd}
            return {"vendor": vendor, "_metab": metab}

        rows = [subj("Siemens", c) for c in (0.66, 0.67, 0.65, 0.66, 0.64, 0.67)]
        rows.append(subj("Siemens", 5.0))                 # MAD outlier, still confident
        rows.append(subj("Siemens", 0.66, naa_sd=METAB_SD_CEILING + 5))  # SD-gated out
        out = {r["metabolite"]: r for r in _biggaba_metabolite_relative_rows(rows)}
        naa = out["NAA"]
        self.assertEqual(naa["n"], 6)          # SD-gate drops 1, MAD drops the 5.0 outlier
        self.assertEqual(naa["n_outliers"], 1)
        self.assertAlmostEqual(naa["cr_median"], 0.66, places=2)
        self.assertLess(naa["cr_cv_percent"], 5.0)
        self.assertEqual(naa["consistent"], "yes")
        # A metabolite nobody fit confidently is reported with n=0, blank consistency.
        self.assertEqual(out["Glu"]["n"], 0)
        self.assertEqual(out["Glu"]["consistent"], "")

    def test_qc_gate(self):
        from mrs_megapress_lcmodel.biggaba import _qc

        self.assertEqual(_qc(10, 0.12), (True, "pass"))
        self.assertEqual(_qc(35, 0.12), (False, "crlb>20"))
        self.assertEqual(_qc(10, 5.0), (True, "pass"))  # the value itself is not limited
        self.assertEqual(_qc(999, float("nan")), (False, "no_fit"))

    def test_biggaba_control_stiff_baseline_full_basis(self):
        # megapress-biggaba diff: stiff spline baseline, no chuse1 restriction.
        opts = dict(control_options("megapress-biggaba", "diff"))
        self.assertEqual(opts["dkntmn"], 0.55)
        self.assertNotIn("nuse1", opts)
        self.assertFalse(any(k.startswith("chuse1") for k in opts))
        self.assertNotIn("vitro", opts)  # in-vivo

    def test_tissue_water_scaling(self):
        from mrs_megapress_lcmodel.biggaba import tissue_water_scaling

        # Pure white matter reduces to ~the LCModel default WCONC (35880).
        wconc, atth2o, attmet = tissue_water_scaling(0.0, 1.0, 0.0)
        self.assertAlmostEqual(wconc, 36080.0, delta=1.0)
        self.assertTrue(0.0 < atth2o < 1.0 and 0.0 < attmet < 1.0)
        # More CSF raises the metabolite-dilution correction (wconc / (1-fCSF)).
        wconc_csf, _, _ = tissue_water_scaling(0.4, 0.4, 0.2)
        self.assertGreater(wconc_csf, tissue_water_scaling(0.5, 0.5, 0.0)[0])

    def test_reference_peak_locks_creatine(self):
        from mrs_megapress_lcmodel.biggaba import _reference_peak, _spec
        from mrs_megapress_lcmodel.preprocess import ppm_axis

        dwell, hzpppm, n = 5e-4, 123.25, 2048
        axis = np.fft.fftshift(np.fft.fftfreq(n, d=dwell))
        ppm_local = 4.7 - axis / hzpppm
        # Cr peak placed 0.1 ppm off target (at 3.127); referencing must recentre it.
        spectrum = np.exp(-((ppm_local - 3.127) ** 2) / (2 * 0.02 ** 2)).astype(complex)
        fid = np.fft.ifft(np.fft.ifftshift(spectrum))
        referenced, shift = _reference_peak(fid, dwell, hzpppm, 3.027, 0.2)
        ppm = ppm_axis(n, dwell, hzpppm)
        peak_ppm = float(ppm[int(np.argmax(np.abs(_spec(referenced))))])
        self.assertAlmostEqual(peak_ppm, 3.027, delta=0.02)
        self.assertNotEqual(shift, 0.0)

    def test_cli_help_smoke(self):
        proc = subprocess.run(
            [sys.executable, "-m", "mrs_megapress_lcmodel", "--help"],
            text=True,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=False,
        )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("install-inputs", proc.stdout)

    def test_input_registry_reports_public_and_internal_routes(self):
        from mrs_megapress_lcmodel.input_registry import dataset_status_rows

        with tempfile.TemporaryDirectory() as tmp:
            with patch.dict("os.environ", {}, clear=True):
                rows = {r["name"]: r for r in dataset_status_rows(Path(tmp) / "external")}
        self.assertEqual(rows["benchmark"]["status"], "MISSING")
        self.assertIn("install-inputs --dataset benchmark --mode public", rows["benchmark"]["public_install"])
        self.assertIn("NITRC", rows["biggaba"]["public_source"])
        self.assertIn("--mode internal", rows["biggaba"]["internal_install"])
        self.assertIn("DRUM", rows["fitchallenge"]["public_source"])
        self.assertIn("GIN", rows["wand"]["public_source"])

    def test_install_inputs_public_dry_run(self):
        from contextlib import redirect_stdout
        from io import StringIO
        from mrs_megapress_lcmodel.input_registry import INPUT_DATASETS, install_dataset

        buf = StringIO()
        with tempfile.TemporaryDirectory() as tmp:
            with patch.dict("os.environ", {}, clear=True):
                with redirect_stdout(buf):
                    install_dataset(
                        INPUT_DATASETS["basis"],
                        mode="public",
                        external_root=Path(tmp) / "external",
                        dry_run=True,
                    )
        out = buf.getvalue()
        self.assertIn("git clone", out)
        self.assertIn("data-mrsnet-basis", out)

    def test_install_inputs_all_public_dry_run_never_uses_internal_git(self):
        with patch.dict("os.environ", {}, clear=True):
            proc = subprocess.run(
                [
                    sys.executable,
                    "-m",
                    "mrs_megapress_lcmodel",
                    "install-inputs",
                    "--all-public",
                    "--root",
                    tempfile.mkdtemp(),
                    "--dry-run",
                    "--no-lfs-pull",
                ],
                text=True,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                check=False,
            )
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertIn("data-megapress-spectra.git", proc.stdout)
        self.assertIn("data-mrsnet-basis.git", proc.stdout)
        self.assertIn("GIT_LFS_SKIP_SMUDGE=1", proc.stdout)
        self.assertIn("NITRC", proc.stdout)
        self.assertIn("DRUM", proc.stdout)
        self.assertIn("GIN/G-Node", proc.stdout)
        self.assertNotIn("git@qyber", proc.stdout)

    def test_install_inputs_existing_git_checkout_reports_status(self):
        from contextlib import redirect_stdout
        from io import StringIO
        from mrs_megapress_lcmodel.input_registry import INPUT_DATASETS, install_dataset

        buf = StringIO()
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            checkout = root / "external" / "basis-dist"
            checkout.mkdir(parents=True)
            subprocess.run(["git", "init"], cwd=checkout, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=True)
            subprocess.run(
                ["git", "remote", "add", "origin", "https://qyber.black/mrs/data-mrsnet-basis.git"],
                cwd=checkout,
                check=True,
            )
            (checkout / "lcmodel" / "megapress").mkdir(parents=True)
            (checkout / "lcmodel" / "megapress" / "MEGAPRESS_edit_off_Siemens_3T.basis").write_text("basis")
            (checkout / "lcmodel" / "megapress" / "MEGAPRESS_difference_Siemens_3T_kasier.basis").write_text("basis")
            with patch.dict("os.environ", {}, clear=True):
                with redirect_stdout(buf):
                    install_dataset(
                        INPUT_DATASETS["basis"],
                        mode="public",
                        external_root=root / "external",
                        check_only=True,
                    )
        out = buf.getvalue()
        self.assertIn("basis: OK", out)
        self.assertIn("git", out)
        self.assertIn("data-mrsnet-basis", out)

    def test_lcmodel_no_auto_setup_failure_is_actionable(self):
        from mrs_megapress_lcmodel.lcmodel import resolve_lcmodel_binary

        with tempfile.TemporaryDirectory() as tmp:
            with self.assertRaisesRegex(SystemExit, "setup-lcmodel"):
                resolve_lcmodel_binary(
                    None,
                    install_dir=Path(tmp) / "lcmodel",
                    auto_setup=False,
                )


class SamplesBeforeEchoTests(unittest.TestCase):
    """The reader drops what a sequence records before the echo."""

    @staticmethod
    def _image(points: int, acquired: int, before: int, acquisitions: int = 4) -> MagicMock:
        image = MagicMock(spec=["unsorted", "fullSize", "dataSize", "iceParam", "cutOff", "freeParam", "NAcq"])
        ramp = np.arange(points, dtype=complex)[:, None, None]
        image.unsorted.return_value = np.broadcast_to(ramp, (points, 2, acquisitions)).copy()
        image.fullSize, image.dataSize, image.NAcq = [acquired], [points], acquisitions
        image.iceParam = np.zeros((acquisitions, 24))
        image.iceParam[:, 4] = before
        image.cutOff = np.zeros((acquisitions, 2))
        image.freeParam = np.zeros((acquisitions, 4))
        return image

    def test_count_is_scaled_and_its_place_depends_on_the_sequence(self) -> None:
        image = self._image(2080, 4160, 26)
        self.assertEqual(samples_before_echo(image, "%CustomerSeq%\\eja_svs_mpress", 4160, 2080), 13)
        self.assertEqual(samples_before_echo(image, "%CustomerSeq%\\svs_edit_529", 4160, 2080), 0)
        self.assertEqual(samples_before_echo(image, "%CustomerSeq%\\svs_edit", 4160, 2080), 0)

    def test_counts_that_differ_or_do_not_fit_are_errors(self) -> None:
        image = self._image(2080, 4160, 25)
        with self.assertRaises(RuntimeError):
            samples_before_echo(image, "eja_svs_mpress", 4160, 2080)
        image.iceParam[0, 4] = 24
        with self.assertRaises(RuntimeError):
            samples_before_echo(image, "eja_svs_mpress", 4160, 2080)

    def test_reader_starts_at_the_echo_for_data_and_phase_correction(self) -> None:
        meas = {"image": self._image(2080, 4160, 26), "phasecor": self._image(2080, 4160, 26),
                "noise": self._image(2080, 4160, 26),
                "hdr": {"Config": {"SequenceFileName": "%CustomerSeq%\\eja_svs_mpress"}}}
        with patch("mrs_megapress_lcmodel.scanner_dat.twix_measurement", return_value=meas):
            data, metadata = read_twix_data(Path("x.dat"), False, include_auxiliary=True)
        self.assertEqual(data.shape[0], 2067)
        self.assertEqual(data[0, 0, 0], 13)
        self.assertEqual(metadata["samples_before_echo_removed"], 13)
        self.assertEqual(metadata["_auxiliary"]["phasecor"][0, 0, 0], 13)
        self.assertEqual(metadata["_auxiliary"]["noise"].shape[0], 2080)


def _edited_pair(
    shift_hz: float = 0.0, points: int = 1024, dwell: float = 5e-4, hzpppm: float = 123.2
) -> tuple[np.ndarray, np.ndarray]:
    """One transient with editing off and one with it on: NAA at 2.01 ppm only when off."""
    time = np.arange(points) * dwell

    def peak(ppm: float) -> np.ndarray:
        return np.exp(-2j * np.pi * (ppm - 4.7) * hzpppm * time - 15 * time)

    off = peak(2.01) + 0.6 * peak(3.03)
    on = (0.05 * peak(2.01) + 0.6 * peak(3.03)) * np.exp(2j * np.pi * shift_hz * time)
    return off[:, None], on[:, None]


class EditStateTests(unittest.TestCase):
    def test_states_are_told_apart_by_naa_and_not_by_energy(self) -> None:
        from mrs_megapress_lcmodel.preprocess import classify_on_off, naa_on_to_off

        off, on = _edited_pair()
        self.assertLess(naa_on_to_off(off, on, 5e-4, 123.2), 0.2)
        loud = on[:, 0] + 30 * np.exp(-40 * np.arange(1024) * 5e-4)  # water left
        for first, second, swapped in ((off, on, False), (on, off, True), (off, loud[:, None], False)):
            a, b, was = classify_on_off(first, second, 5e-4, 123.2)
            self.assertEqual(was, swapped)
            np.testing.assert_array_equal(a, off)
        self.assertFalse(classify_on_off(on, off)[2])  # no axis, so the labels stay

    def test_the_difference_keeps_its_sign_for_any_phase(self) -> None:
        from mrs_megapress_lcmodel.preprocess import invert_diff_if_needed

        off, on = (state[:, 0] for state in _edited_pair())
        for phase in np.deg2rad([0, 90, 135, 180, 270]):
            turned, diff = off * np.exp(1j * phase), (on - off) * np.exp(1j * phase)
            self.assertFalse(invert_diff_if_needed(turned, diff, 5e-4, 123.2)[1])
            self.assertTrue(invert_diff_if_needed(turned, -diff, 5e-4, 123.2)[1])

    def test_exchanged_states_give_a_warning(self) -> None:
        from mrs_megapress_lcmodel.scanner_dat import warn_if_states_are_exchanged

        output = io.StringIO()
        with contextlib.redirect_stdout(output):
            self.assertFalse(warn_if_states_are_exchanged(Path("a.dat"), float("nan")))
            self.assertFalse(warn_if_states_are_exchanged(Path("a.dat"), 0.3))
            self.assertTrue(warn_if_states_are_exchanged(Path("a.dat"), 5.0))
        self.assertIn("a.dat: NAA is 5.0 times", output.getvalue())

    def test_presets_have_the_states_of_their_sequences(self) -> None:
        from mrs_megapress_lcmodel.series_info import STAGE1_PRESET_DEFAULTS

        for name, preset in STAGE1_PRESET_DEFAULTS.items():
            counter = preset["edit_counter"]
            expected = (0, 1) if counter["name"] == "Eco" else (1, 0)
            self.assertEqual((counter["off"], counter["on"]), expected, name)

    def test_alignment_of_the_states_finds_a_shift_on_creatine(self) -> None:
        from mrs_megapress_lcmodel.preprocess import edit_subspec_align_l2

        off, on = _edited_pair(shift_hz=4.0)
        _off, aligned, shift, _phase = edit_subspec_align_l2(off[:, 0], on[:, 0], 5e-4, 123.2)
        self.assertAlmostEqual(shift, -4.0, delta=0.5)
        ppm = 4.7 - np.fft.fftshift(np.fft.fftfreq(1024, 5e-4)) / 123.2
        band = (ppm > 2.9) & (ppm < 3.15)
        residual = np.abs(np.fft.fftshift(np.fft.fft(aligned - off[:, 0])))[band].max()
        self.assertLess(residual, 0.1 * np.abs(np.fft.fftshift(np.fft.fft(off[:, 0])))[band].max())


    def test_referencing_moves_both_states_by_the_shift_of_naa_with_editing_off(self) -> None:
        from mrs_megapress_lcmodel.preprocess import process_edit_transients

        off, on = _edited_pair()
        ramp = np.exp(2j * np.pi * 8.0 * np.arange(1024) * 5e-4)[:, None]
        pair = [np.repeat(state * ramp, 4, axis=1) for state in (off, on)]
        spectra, meta = process_edit_transients(*pair, 5e-4, profile="dat-realign-full", hzpppm=123.2)
        self.assertAlmostEqual(meta["preprocess_naa_shift_hz"], -8.0, delta=1.0)
        spectrum = np.abs(np.fft.fftshift(np.fft.fft(spectra["diff"])))
        ppm = 4.7 - np.fft.fftshift(np.fft.fftfreq(1024, 5e-4)) / 123.2
        creatine, naa = (spectrum[np.abs(ppm - at) < 0.1].max() for at in (3.03, 2.01))
        self.assertLess(creatine, 0.05 * naa)


class ProfileRequestTests(unittest.TestCase):
    def test_none_runs_none_and_auto_runs_the_recorded_profile(self) -> None:
        from mrs_megapress_lcmodel.series_info import (
            QuantSourceConfig,
            QuantVariantConfig,
            resolve_series_preprocess,
        )

        info = MagicMock(stage2_default="none")
        info.resolved_quant_config = {
            "off": QuantVariantConfig(
                scanner_dat=QuantSourceConfig(preprocess_profile="dat-realign-full", arm_id="a")
            )
        }
        self.assertEqual(resolve_series_preprocess(info, "scanner_dat", "none", variant="off"), "none")
        self.assertEqual(resolve_series_preprocess(info, "scanner_dat", "auto", variant="off"), "dat-realign-full")
        self.assertEqual(resolve_series_preprocess(info, "scanner_dat", "dat-pair-diff", variant="off"), "dat-pair-diff")


class FinishedFitTests(unittest.TestCase):
    def test_only_a_completed_fit_of_the_same_inputs_is_kept(self) -> None:
        from mrs_megapress_lcmodel.lcmodel import _input_hashes, _is_finished

        with tempfile.TemporaryDirectory() as tmp:
            job = Path(tmp)
            (job / "control.file").write_text("control")
            (job / "data.raw").write_text("signal")
            inputs = _input_hashes(job)
            record = job / "lcmodel_status.json"
            (job / "out.table").write_text("table")
            self.assertFalse(_is_finished(job, inputs))  # no record of the fit
            record.write_text(json.dumps({"returncode": 0, **inputs}))
            self.assertTrue(_is_finished(job, inputs))
            (job / "out.table").write_text("")
            self.assertFalse(_is_finished(job, inputs))  # stopped
            (job / "out.table").write_text("table")
            (job / "data.raw").write_text("another signal")
            self.assertFalse(_is_finished(job, _input_hashes(job)))
            record.write_text(json.dumps({"returncode": 1, **_input_hashes(job)}))
            self.assertFalse(_is_finished(job, _input_hashes(job)))


class ArmSelectionTests(unittest.TestCase):
    @staticmethod
    def _rows(errors: dict[str, list[float]]) -> list[dict]:
        return [
            {"series": "E1", "variant": "diff", "arm_id": arm, "index": i, "spectrum_overall_nmae": value}
            for arm, values in errors.items() for i, value in enumerate(values)
        ]

    def test_an_arm_with_fewer_spectra_cannot_win(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import select_arms

        row, = select_arms(self._rows({"a": [0.2, 0.2, 0.2], "b": [0.3, 0.3, 0.3], "c": [0.01]}))
        self.assertEqual((row["selected_arm"], row["matched_spectra"]), ("a", 3))
        self.assertEqual((row["arms_compared"], row["arms_with_fewer_spectra"]), (2, 1))

    def test_leave_one_out_chooses_without_the_scored_spectrum(self) -> None:
        from mrs_megapress_lcmodel.benchmark_matrix import select_arms

        row, = select_arms(self._rows({"a": [0.0, 0.3, 0.3], "b": [0.25, 0.25, 0.15]}))
        self.assertEqual(row["selected_arm"], "a")
        self.assertAlmostEqual(row["mae"], 0.2)
        # Without spectrum 0 arm b is better; without 1 and 2 arm a is.
        self.assertAlmostEqual(row["leave_one_out_mae"], (0.25 + 0.3 + 0.3) / 3)


class TissueCorrectionTests(unittest.TestCase):
    def test_sites_of_both_acquisitions_find_their_fractions(self) -> None:
        import re

        source = Path("mrs_megapress_lcmodel/biggaba.py").read_text()
        pattern = re.search(r'site_key = re\.sub\(r"([^"]+)"', source).group(1)
        self.assertEqual([re.sub(pattern, "", s) for s in ("S1_MP", "G7_P", "P10")], ["S1", "G7", "P10"])

    def test_creatine_gets_its_own_relaxation_in_the_water_scale(self) -> None:
        from mrs_megapress_lcmodel import biggaba

        used = biggaba.metabolite_attenuation(biggaba.GABA_T1, biggaba.GABA_T2)
        own = biggaba.metabolite_attenuation(biggaba.CR_T1, biggaba.CR_T2)
        factor = biggaba._creatine_relaxation({"tissue_corrected": True, "metabolite_attenuation": used})
        self.assertAlmostEqual(factor, used / own)
        self.assertEqual(biggaba._creatine_relaxation({"tissue_corrected": False, "metabolite_attenuation": 1.0}), 1.0)


class SubSpectrumAlignmentTests(unittest.TestCase):
    dwell, hzpppm = 5e-4, 123.2

    def _state(self, naa: float, *, water_ppm: float = 4.68, choline: float = 0.5, seed: int | None = None) -> np.ndarray:
        t = np.arange(2048) * self.dwell
        peaks = ((water_ppm, 1.0), (3.92, 0.6), (3.2, choline), (3.03, 1.0), (2.01, naa))
        fid = sum(a * np.exp(2j * np.pi * (4.7 - ppm) * self.hzpppm * t - 12 * t) for ppm, a in peaks)
        if seed is not None:
            noise = np.random.default_rng(seed)
            fid = fid + 0.4 * (noise.normal(size=t.size) + 1j * noise.normal(size=t.size))
        return fid

    def test_noisy_choline_does_not_move_on_by_a_wrong_peak(self) -> None:
        from mrs_megapress_lcmodel.biggaba import _align_subspec_water

        for seed in range(8):
            off = self._state(1.5, choline=0.2, seed=2 * seed)
            on = self._state(0.0, choline=0.2, seed=2 * seed + 1)
            _, meta = _align_subspec_water(off, on, self.dwell, self.hzpppm)
            self.assertLess(abs(meta["subspec_shift_hz"]), 2.0)

    def test_a_large_shift_is_found_from_the_peaks(self) -> None:
        from mrs_megapress_lcmodel.biggaba import _align_subspec_water

        t = np.arange(2048) * self.dwell
        for hertz in (-20.0, 20.0):
            on = self._state(0.0) * np.exp(2j * np.pi * hertz * t)
            _, meta = _align_subspec_water(self._state(1.5), on, self.dwell, self.hzpppm)
            self.assertAlmostEqual(meta["subspec_shift_hz"], -hertz, delta=0.2)

    def test_choline_is_used_when_water_differs_between_the_states(self) -> None:
        from mrs_megapress_lcmodel.biggaba import _align_subspec_water

        t = np.arange(2048) * self.dwell
        on = self._state(0.0, water_ppm=4.75) * np.exp(2j * np.pi * 2.0 * t)
        _, meta = _align_subspec_water(self._state(1.5), on, self.dwell, self.hzpppm)
        self.assertEqual(meta["subspec_reference"], "choline")
        self.assertAlmostEqual(meta["subspec_shift_hz"], -2.0, delta=0.2)


class RobustSpreadTests(unittest.TestCase):
    def test_an_extreme_fit_does_not_set_the_spread(self) -> None:
        from mrs_megapress_lcmodel.biggaba import _robust_cv

        values = [0.20, 0.22, 0.24, 0.26, 0.28]
        self.assertAlmostEqual(_robust_cv(values), 100 * 1.4826 * 0.02 / 0.24)
        self.assertAlmostEqual(_robust_cv([*values[:-1], 5.0]), _robust_cv(values))


class FitChallengeNameTests(unittest.TestCase):
    def test_sums_match_in_any_order(self) -> None:
        from mrs_megapress_lcmodel.fitchallenge import _norm_name

        self.assertEqual(_norm_name("Glc + Tau"), _norm_name("Tau+Glc"))
        self.assertNotEqual(_norm_name("Cr+PCr"), _norm_name("Cr"))

    def test_a_missing_sum_has_the_bound_of_full_correlation(self) -> None:
        from mrs_megapress_lcmodel.fitchallenge import _sum_of_parts

        self.assertEqual(_sum_of_parts([(3.0, 10), (1.0, 30)]), (4.0, 15))
        self.assertEqual(_sum_of_parts([(0.0, 999), (2.0, 20)]), (2.0, 20))
        self.assertEqual(_sum_of_parts([(0.0, 999), (0.0, 999)]), (0.0, 999))



class BothBasesTests(unittest.TestCase):
    """Edited in vivo results are given for the Kaiser and the Govindaraju basis."""

    def test_summaries_are_published_beside_the_first(self):
        from mrs_megapress_lcmodel.release import publish_quant_results as publish

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            for name in ("one", "two"):
                (root / name).mkdir()
                (root / name / "biggaba_reproducibility.csv").write_text(f"from\n{name}\n")
            command = ["publish", "wand", "--run", f"{root}/one", "--results", f"{root}/out"]
            with patch.object(sys, "argv", [*command, "--beside", f"second:{root}/two"]), \
                    contextlib.redirect_stdout(io.StringIO()):
                publish.main()
            self.assertIn("one", (root / "out/biggaba_reproducibility.csv").read_text())
            self.assertIn("two", (root / "out/second/biggaba_reproducibility.csv").read_text())
            with patch.object(sys, "argv", [*command, "--beside", f"second:{root}/none"]), \
                    contextlib.redirect_stderr(io.StringIO()), self.assertRaises(SystemExit):
                publish.main()

    def test_the_combined_baseline_has_both(self):
        from mrs_megapress_lcmodel.release.write_relative_concentration_baseline import _biggaba_section, _wand_section

        head = "grouping,group,n_subjects,n_qc_pass,gaba_cr_median,gaba_cr_robust_cv_percent\n"
        with tempfile.TemporaryDirectory() as tmp:
            first, second = Path(tmp), Path(tmp) / "govindaraju"
            second.mkdir()
            for folder, median, mae in ((first, 0.25, 0.2), (second, 0.5, 0.1)):
                (folder / "biggaba_reproducibility.csv").write_text(head + f"site,occipital,9,8,{median},7.0\n")
                match = {"calibration_factor": 0.4, "max_normalised_mae": mae, "rows": []}
                (folder / "biggaba_reference_match.json").write_text(json.dumps(match))
            flat = []
            wand, biggaba = "\n".join(_wand_section(first, flat)), "\n".join(_biggaba_section(first, flat))
        self.assertIn("| occipital | 9 | 0.25, 7.0% (8) | 0.5, 7.0% (8) |", wand)
        self.assertIn("| Kaiser | x0.400 | 0.200 |", biggaba)
        self.assertIn("| Govindaraju | x0.400 | 0.100 |", biggaba)
        self.assertEqual([r["value"] for r in flat], ["0.25", "0.5", "0.200", "0.100"])


if __name__ == "__main__":
    unittest.main()
