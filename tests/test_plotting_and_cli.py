"""Integration tests for plotting functions and CLI workflow."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from ecg_analysis.analysis import compare_record
from ecg_analysis.cli import main
from ecg_analysis.entry import DEFAULT_DB_DIR, ECGEntry
from ecg_analysis.plotting import (
    plot_average_waveforms,
    plot_comparison_dashboard,
    plot_frequency_spectrum,
    plot_single_beat_comparison,
    plot_stft_spectrogram_comparison,
    plot_wavelet_scalogram_comparison,
)


def test_all_plotting_functions_save_non_empty_pngs(tmp_path: Path) -> None:
    entry = ECGEntry(200, db_dir=DEFAULT_DB_DIR, use_reference_annotations=True)
    comp = compare_record(entry, window_samples=120)

    normal_idx = entry.first_valid_beat_index("N", window_samples=120)
    pvc_idx = entry.first_valid_beat_index("V", window_samples=120)
    assert normal_idx is not None and pvc_idx is not None

    targets = [
        (
            tmp_path / "single.png",
            plot_single_beat_comparison(
                entry,
                normal_beat_idx=normal_idx,
                arrhythmia_beat_idx=pvc_idx,
                window_samples=120,  # Non-default window regression check
                save_path=tmp_path / "single.png",
            ),
        ),
        (
            tmp_path / "avg.png",
            plot_average_waveforms(comp, save_path=tmp_path / "avg.png"),
        ),
        (
            tmp_path / "fft.png",
            plot_frequency_spectrum(comp, save_path=tmp_path / "fft.png"),
        ),
        (
            tmp_path / "cwt.png",
            plot_wavelet_scalogram_comparison(comp, save_path=tmp_path / "cwt.png"),
        ),
        (
            tmp_path / "stft.png",
            plot_stft_spectrogram_comparison(comp, save_path=tmp_path / "stft.png"),
        ),
        (
            tmp_path / "dashboard.png",
            plot_comparison_dashboard(comp, save_path=tmp_path / "dashboard.png"),
        ),
    ]

    for path, fig in targets:
        assert path.is_file()
        assert path.stat().st_size > 5_000
        plt.close(fig)


def test_cli_generates_figures_json_and_csv(tmp_path: Path) -> None:
    exit_code = main(
        [
            "--records",
            "200",
            "--output-dir",
            str(tmp_path),
            "--use-reference",
        ]
    )
    assert exit_code == 0

    record_dir = tmp_path / "record_200"
    for filename in (
        "single_beat_comparison.png",
        "average_waveforms.png",
        "fft_spectrum.png",
        "cwt_scalogram.png",
        "stft_spectrogram.png",
        "dashboard.png",
    ):
        assert (record_dir / filename).is_file()

    json_data = json.loads((tmp_path / "metrics_summary.json").read_text(encoding="utf-8"))
    assert len(json_data) == 1
    assert json_data[0]["record_id"] == "200"

    with (tmp_path / "metrics_summary.csv").open("r", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    assert len(rows) == 1
    assert rows[0]["record_id"] == "200"


def test_cli_list_records_succeeds(capsys) -> None:
    exit_code = main(["--list-records"])
    assert exit_code == 0
    captured = capsys.readouterr()
    assert "Found 48 records" in captured.out
    assert "200" in captured.out
