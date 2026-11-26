"""Unit tests for ECG morphological, FFT, CWT, and STFT analysis."""

from __future__ import annotations

import warnings
from pathlib import Path

import numpy as np
import pytest

from ecg_analysis.analysis import (
    compare_record,
    compute_cwt,
    compute_fft,
    compute_morphology,
    compute_stft,
)
from ecg_analysis.entry import DEFAULT_DB_DIR, ECGEntry, is_record_downloaded


def test_compute_morphology_on_synthetic_signal() -> None:
    fs = 360.0
    waveform = np.array([-1.0, 0.0, 2.0, 0.0], dtype=np.float64)
    metrics = compute_morphology(waveform, fs=fs)

    assert metrics.max_mv == pytest.approx(2.0)
    assert metrics.min_mv == pytest.approx(-1.0)
    assert metrics.peak_to_peak_mv == pytest.approx(3.0)
    assert metrics.rms_mv == pytest.approx(np.sqrt(5.0 / 4.0))
    assert metrics.energy == pytest.approx(5.0 / fs)
    assert metrics.duration_ms == pytest.approx((4 / fs) * 1000.0)


def test_compute_fft_recovers_sine_frequency_and_amplitude() -> None:
    fs = 360.0
    n_samples = 360  # 1 second -> 1 Hz frequency resolution
    t = np.arange(n_samples) / fs
    sine_wave = 1.5 * np.sin(2.0 * np.pi * 15.0 * t) + 2.0  # DC offset removed by detrend

    result = compute_fft(sine_wave, fs=fs, max_freq=60.0, detrend=True)

    assert result.peak_freq_hz == pytest.approx(15.0, abs=0.1)
    assert result.peak_magnitude == pytest.approx(1.5, abs=0.05)
    assert result.spectral_centroid_hz == pytest.approx(15.0, abs=0.5)
    assert result.low_band_energy_ratio < 0.05


def test_compute_cwt_recovers_localized_burst() -> None:
    fs = 360.0
    n_samples = 360
    t = (np.arange(n_samples) - n_samples / 2.0) / fs
    # Gaussian-enveloped 12 Hz burst centered at t = +0.05 s
    burst = np.exp(-0.5 * ((t - 0.05) / 0.04) ** 2) * np.cos(2.0 * np.pi * 12.0 * (t - 0.05))

    result = compute_cwt(burst, fs=fs, wavelet="morl", max_freq=50.0)

    assert result.peak_freq_hz == pytest.approx(12.0, abs=2.0)
    assert result.peak_time_s == pytest.approx(0.05, abs=0.03)
    assert np.all(result.frequencies_hz <= 50.0)
    assert result.magnitudes.shape == (len(result.frequencies_hz), n_samples)


def test_compute_stft_handles_zero_signal_and_short_windows_without_warnings() -> None:
    fs = 360.0
    zeros = np.zeros(32, dtype=np.float64)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        result = compute_stft(zeros, fs=fs, nperseg=64, noverlap=48, max_freq=60.0)

    assert not caught
    assert np.all(np.isfinite(result.power_db))
    assert np.all(result.frequencies_hz <= 60.0)


def test_compare_record_pvc_has_lower_spectral_centroid_than_normal(
    synthetic_db_dir: Path,
) -> None:
    entry = ECGEntry(
        900,
        db_dir=synthetic_db_dir,
        use_reference_annotations=True,
        download=False,
    )
    comparison = compare_record(entry, window_samples=100)

    assert comparison.arrhythmia.fft.spectral_centroid_hz < comparison.normal.fft.spectral_centroid_hz
    assert (
        comparison.arrhythmia.fft.low_band_energy_ratio
        > comparison.normal.fft.low_band_energy_ratio
    )
    payload = comparison.to_dict()
    assert payload["record_id"] == "900"
    assert payload["deltas"]["fft_centroid_diff_hz"] < 0


@pytest.mark.skipif(
    not is_record_downloaded("200", DEFAULT_DB_DIR),
    reason="MIT-BIH record 200 is not downloaded locally",
)
def test_compare_record_on_mitdb_200() -> None:
    entry = ECGEntry(200, db_dir=DEFAULT_DB_DIR, use_reference_annotations=True, download=False)
    comparison = compare_record(entry, window_samples=100)
    assert comparison.arrhythmia.fft.spectral_centroid_hz < comparison.normal.fft.spectral_centroid_hz
    assert comparison.arrhythmia.cwt.peak_freq_hz < comparison.normal.cwt.peak_freq_hz
