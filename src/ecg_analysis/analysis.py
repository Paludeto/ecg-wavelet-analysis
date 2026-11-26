"""Spectral, time-frequency, and morphological analysis for ECG beat waveforms."""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

import numpy as np
import pywt
from scipy.signal import spectrogram

from ecg_analysis.entry import BEAT_ANNOTATIONS, BeatTemplate, ECGEntry


@dataclass(frozen=True)
class MorphologyMetrics:
    """Time-domain morphological metrics for a single or averaged ECG beat."""

    peak_to_peak_mv: float
    max_mv: float
    min_mv: float
    rms_mv: float
    energy: float
    duration_ms: float


@dataclass(frozen=True)
class FFTResult:
    """One-sided Fast Fourier Transform (FFT) spectrum and summary metrics."""

    frequencies_hz: np.ndarray
    magnitudes: np.ndarray
    peak_freq_hz: float
    peak_magnitude: float
    spectral_centroid_hz: float
    median_freq_hz: float
    low_band_energy_ratio: float  # Fraction of spectral energy below 10 Hz


@dataclass(frozen=True)
class CWTResult:
    """Continuous Wavelet Transform (CWT) scalogram and peak metrics."""

    times_s: np.ndarray
    frequencies_hz: np.ndarray
    coefficients: np.ndarray
    magnitudes: np.ndarray
    peak_magnitude: float
    peak_freq_hz: float
    peak_time_s: float
    wavelet: str


@dataclass(frozen=True)
class STFTResult:
    """Short-Time Fourier Transform (STFT) spectrogram and peak metrics."""

    times_s: np.ndarray
    frequencies_hz: np.ndarray
    power_db: np.ndarray
    peak_power_db: float
    peak_freq_hz: float
    peak_time_s: float


@dataclass(frozen=True)
class BeatAnalysis:
    """Complete time, frequency, and time-frequency analysis of a beat class."""

    beat_type: str
    beat_label: str
    template: BeatTemplate
    morphology: MorphologyMetrics
    fft: FFTResult
    cwt: CWTResult
    stft: STFTResult

    def to_dict(self) -> dict[str, Any]:
        return {
            "beat_type": self.beat_type,
            "beat_label": self.beat_label,
            "beat_count": self.template.count,
            "morphology": {
                "peak_to_peak_mv": round(self.morphology.peak_to_peak_mv, 4),
                "max_mv": round(self.morphology.max_mv, 4),
                "min_mv": round(self.morphology.min_mv, 4),
                "rms_mv": round(self.morphology.rms_mv, 4),
                "energy": round(self.morphology.energy, 4),
                "duration_ms": round(self.morphology.duration_ms, 2),
            },
            "fft": {
                "peak_freq_hz": round(self.fft.peak_freq_hz, 3),
                "peak_magnitude": round(self.fft.peak_magnitude, 4),
                "spectral_centroid_hz": round(self.fft.spectral_centroid_hz, 3),
                "median_freq_hz": round(self.fft.median_freq_hz, 3),
                "low_band_energy_ratio_lt10hz": round(self.fft.low_band_energy_ratio, 4),
            },
            "cwt": {
                "wavelet": self.cwt.wavelet,
                "peak_magnitude": round(self.cwt.peak_magnitude, 4),
                "peak_freq_hz": round(self.cwt.peak_freq_hz, 3),
                "peak_time_s": round(self.cwt.peak_time_s, 4),
            },
            "stft": {
                "peak_power_db": round(self.stft.peak_power_db, 3),
                "peak_freq_hz": round(self.stft.peak_freq_hz, 3),
                "peak_time_s": round(self.stft.peak_time_s, 4),
            },
        }


@dataclass(frozen=True)
class RecordComparison:
    """Side-by-side comparison between normal and arrhythmic beats in one ECG record."""

    record_id: str
    fs: float
    lead: str
    window_samples: int
    normal_symbol: str
    arrhythmia_symbol: str
    normal: BeatAnalysis
    arrhythmia: BeatAnalysis
    record_summary: dict[str, Any]

    def to_dict(self) -> dict[str, Any]:
        return {
            "record_id": self.record_id,
            "fs_hz": self.fs,
            "lead": self.lead,
            "window_samples": self.window_samples,
            "record_summary": self.record_summary,
            "normal": self.normal.to_dict(),
            "arrhythmia": self.arrhythmia.to_dict(),
            "deltas": {
                "cwt_peak_freq_diff_hz": round(
                    self.arrhythmia.cwt.peak_freq_hz - self.normal.cwt.peak_freq_hz, 3
                ),
                "cwt_peak_mag_ratio": round(
                    self.arrhythmia.cwt.peak_magnitude
                    / max(self.normal.cwt.peak_magnitude, 1e-12),
                    3,
                ),
                "fft_centroid_diff_hz": round(
                    self.arrhythmia.fft.spectral_centroid_hz
                    - self.normal.fft.spectral_centroid_hz,
                    3,
                ),
                "low_band_energy_diff": round(
                    self.arrhythmia.fft.low_band_energy_ratio
                    - self.normal.fft.low_band_energy_ratio,
                    4,
                ),
            },
        }


def _prepare_signal(waveform: np.ndarray, detrend: bool) -> np.ndarray:
    signal = np.asarray(waveform, dtype=np.float64)
    if signal.ndim != 1 or signal.size < 2:
        raise ValueError("waveform must be a 1D array with at least 2 samples.")
    if detrend:
        signal = signal - np.mean(signal)
    return signal


def compute_morphology(waveform: np.ndarray, fs: float) -> MorphologyMetrics:
    """Compute time-domain amplitude and energy metrics for a beat waveform."""
    signal = np.asarray(waveform, dtype=np.float64)
    if signal.ndim != 1 or signal.size == 0:
        raise ValueError("waveform must be a non-empty 1D array.")

    max_mv = float(np.max(signal))
    min_mv = float(np.min(signal))
    rms_mv = float(np.sqrt(np.mean(signal**2)))
    energy = float(np.sum(signal**2) / fs)
    duration_ms = (signal.size / fs) * 1000.0

    return MorphologyMetrics(
        peak_to_peak_mv=max_mv - min_mv,
        max_mv=max_mv,
        min_mv=min_mv,
        rms_mv=rms_mv,
        energy=energy,
        duration_ms=duration_ms,
    )


def compute_fft(
    waveform: np.ndarray,
    fs: float,
    max_freq: float = 60.0,
    detrend: bool = True,
) -> FFTResult:
    """Compute the one-sided FFT magnitude spectrum and spectral distribution metrics."""
    signal = _prepare_signal(waveform, detrend=detrend)
    n_samples = signal.size

    fft_vals = np.fft.rfft(signal)
    magnitudes = (2.0 / n_samples) * np.abs(fft_vals)
    magnitudes[0] /= 2.0
    if n_samples % 2 == 0:
        magnitudes[-1] /= 2.0

    frequencies = np.fft.rfftfreq(n_samples, d=1.0 / fs)
    mask = frequencies <= max_freq
    frequencies = frequencies[mask]
    magnitudes = magnitudes[mask]

    peak_idx = int(np.argmax(magnitudes))
    peak_freq = float(frequencies[peak_idx])
    peak_mag = float(magnitudes[peak_idx])

    power = magnitudes**2
    total_power = float(np.sum(power))
    if total_power > 0.0:
        spectral_centroid = float(np.sum(frequencies * power) / total_power)
        cumulative = np.cumsum(power) / total_power
        median_idx = int(np.searchsorted(cumulative, 0.5))
        median_freq = float(frequencies[min(median_idx, len(frequencies) - 1)])
        low_band_ratio = float(np.sum(power[frequencies < 10.0]) / total_power)
    else:
        spectral_centroid = 0.0
        median_freq = 0.0
        low_band_ratio = 0.0

    return FFTResult(
        frequencies_hz=frequencies,
        magnitudes=magnitudes,
        peak_freq_hz=peak_freq,
        peak_magnitude=peak_mag,
        spectral_centroid_hz=spectral_centroid,
        median_freq_hz=median_freq,
        low_band_energy_ratio=low_band_ratio,
    )


def compute_cwt(
    waveform: np.ndarray,
    fs: float,
    wavelet: str = "morl",
    scales: np.ndarray | None = None,
    max_freq: float = 50.0,
    detrend: bool = True,
) -> CWTResult:
    """Compute the Continuous Wavelet Transform (CWT) scalogram and locate its peak."""
    signal = _prepare_signal(waveform, detrend=detrend)
    cwt_scales = np.arange(1, 128) if scales is None else np.asarray(scales, dtype=np.float64)

    coefficients, frequencies = pywt.cwt(
        signal, cwt_scales, wavelet, sampling_period=1.0 / fs
    )

    mask = frequencies <= max_freq
    if not np.any(mask):
        raise ValueError(
            f"No CWT scales yield frequencies <= {max_freq} Hz for wavelet '{wavelet}'."
        )

    coefficients = coefficients[mask, :]
    frequencies = frequencies[mask]
    magnitudes = np.abs(coefficients)

    half_n = signal.size / 2.0
    times_s = (np.arange(signal.size) - half_n) / fs

    i_freq, i_time = np.unravel_index(int(np.argmax(magnitudes)), magnitudes.shape)

    return CWTResult(
        times_s=times_s,
        frequencies_hz=frequencies,
        coefficients=coefficients,
        magnitudes=magnitudes,
        peak_magnitude=float(magnitudes[i_freq, i_time]),
        peak_freq_hz=float(frequencies[i_freq]),
        peak_time_s=float(times_s[i_time]),
        wavelet=wavelet,
    )


def compute_stft(
    waveform: np.ndarray,
    fs: float,
    nperseg: int = 64,
    noverlap: int = 48,
    max_freq: float = 60.0,
    detrend: bool = True,
) -> STFTResult:
    """Compute the Short-Time Fourier Transform (STFT) spectrogram in decibels."""
    signal = _prepare_signal(waveform, detrend=detrend)
    effective_nperseg = min(nperseg, signal.size)
    effective_noverlap = min(noverlap, effective_nperseg - 1)

    frequencies, times_s, sxx = spectrogram(
        signal,
        fs=fs,
        window="hann",
        nperseg=effective_nperseg,
        noverlap=effective_noverlap,
    )

    # Shift times so 0 s corresponds to the R-peak center of the beat window.
    times_s = times_s - (signal.size / (2.0 * fs))

    mask = frequencies <= max_freq
    frequencies = frequencies[mask]
    sxx = sxx[mask, :]

    power_db = 10.0 * np.log10(np.maximum(sxx, 1e-12))
    i_freq, i_time = np.unravel_index(int(np.argmax(power_db)), power_db.shape)

    return STFTResult(
        times_s=times_s,
        frequencies_hz=frequencies,
        power_db=power_db,
        peak_power_db=float(power_db[i_freq, i_time]),
        peak_freq_hz=float(frequencies[i_freq]),
        peak_time_s=float(times_s[i_time]),
    )


def analyze_beat_template(
    template: BeatTemplate,
    wavelet: str = "morl",
    max_freq_fft: float = 60.0,
    max_freq_cwt: float = 50.0,
    max_freq_stft: float = 60.0,
) -> BeatAnalysis:
    """Run morphology, FFT, CWT, and STFT analysis on an averaged beat template."""
    label = BEAT_ANNOTATIONS.get(template.beat_type, f"Beat '{template.beat_type}'")
    return BeatAnalysis(
        beat_type=template.beat_type,
        beat_label=label,
        template=template,
        morphology=compute_morphology(template.mean, fs=template.fs),
        fft=compute_fft(template.mean, fs=template.fs, max_freq=max_freq_fft),
        cwt=compute_cwt(
            template.mean, fs=template.fs, wavelet=wavelet, max_freq=max_freq_cwt
        ),
        stft=compute_stft(template.mean, fs=template.fs, max_freq=max_freq_stft),
    )


def compare_record(
    entry: ECGEntry,
    normal_symbol: str = "N",
    arrhythmia_symbol: str = "V",
    window_samples: int = 100,
    wavelet: str = "morl",
    max_freq_fft: float = 60.0,
    max_freq_cwt: float = 50.0,
    max_freq_stft: float = 60.0,
) -> RecordComparison:
    """Compare averaged normal beats against arrhythmic beats (default: Normal vs. PVC)."""
    normal_template = entry.calculate_average_beat(
        beat_type=normal_symbol, window_samples=window_samples
    )
    arrhythmia_template = entry.calculate_average_beat(
        beat_type=arrhythmia_symbol, window_samples=window_samples
    )

    if normal_template is None:
        raise ValueError(
            f"Record {entry.record_id} contains no valid '{normal_symbol}' beat windows."
        )
    if arrhythmia_template is None:
        raise ValueError(
            f"Record {entry.record_id} contains no valid '{arrhythmia_symbol}' beat windows."
        )

    normal_analysis = analyze_beat_template(
        normal_template,
        wavelet=wavelet,
        max_freq_fft=max_freq_fft,
        max_freq_cwt=max_freq_cwt,
        max_freq_stft=max_freq_stft,
    )
    arrhythmia_analysis = analyze_beat_template(
        arrhythmia_template,
        wavelet=wavelet,
        max_freq_fft=max_freq_fft,
        max_freq_cwt=max_freq_cwt,
        max_freq_stft=max_freq_stft,
    )

    return RecordComparison(
        record_id=entry.record_id,
        fs=entry.fs,
        lead=entry.lead_name,
        window_samples=window_samples,
        normal_symbol=normal_symbol,
        arrhythmia_symbol=arrhythmia_symbol,
        normal=normal_analysis,
        arrhythmia=arrhythmia_analysis,
        record_summary=entry.summary(),
    )
