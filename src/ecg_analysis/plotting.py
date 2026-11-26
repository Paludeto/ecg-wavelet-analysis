"""Publication-ready Matplotlib visualizations for ECG comparative analysis."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure

from ecg_analysis.analysis import CWTResult, RecordComparison, STFTResult
from ecg_analysis.entry import ECGEntry

# Colorblind-safe Okabe-Ito palette
NORMAL_COLOR = "#0072B2"
ARRHYTHMIA_COLOR = "#D55E00"
ACCENT_COLOR = "#FFFFFF"


def _finalize_figure(
    fig: Figure,
    save_path: str | Path | None = None,
    show: bool = False,
    dpi: int = 150,
) -> Figure:
    if save_path is not None:
        target = Path(save_path)
        target.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(target, dpi=dpi, bbox_inches="tight")
    if show:
        plt.show()
    return fig


def _draw_cwt(ax: Axes, cwt: CWTResult, title: str, fig: Figure) -> None:
    times_ms = cwt.times_s * 1000.0
    mesh = ax.pcolormesh(
        times_ms, cwt.frequencies_hz, cwt.magnitudes, cmap="viridis", shading="gouraud"
    )
    ax.axvline(0.0, color=ACCENT_COLOR, linestyle="--", linewidth=0.9, alpha=0.7)
    ax.scatter(
        [cwt.peak_time_s * 1000.0],
        [cwt.peak_freq_hz],
        color="#F0E442",
        edgecolors="black",
        s=55,
        zorder=5,
        label=f"Peak: {cwt.peak_freq_hz:.1f} Hz ({cwt.peak_magnitude:.2f})",
    )
    ax.set_title(title, fontweight="bold")
    ax.set_xlabel("Time relative to R-peak (ms)")
    ax.set_ylabel("Frequency (Hz)")
    ax.legend(loc="upper right", fontsize=8, framealpha=0.85)
    fig.colorbar(mesh, ax=ax, label="CWT |Coeff|")


def _draw_stft(ax: Axes, stft: STFTResult, title: str, fig: Figure) -> None:
    times_ms = stft.times_s * 1000.0
    mesh = ax.pcolormesh(
        times_ms, stft.frequencies_hz, stft.power_db, cmap="magma", shading="gouraud"
    )
    ax.axvline(0.0, color=ACCENT_COLOR, linestyle="--", linewidth=0.9, alpha=0.7)
    ax.set_title(title, fontweight="bold")
    ax.set_xlabel("Time relative to R-peak (ms)")
    ax.set_ylabel("Frequency (Hz)")
    fig.colorbar(mesh, ax=ax, label="Power (dB)")


def plot_single_beat_comparison(
    entry: ECGEntry,
    normal_beat_idx: int,
    arrhythmia_beat_idx: int,
    window_samples: int = 100,
    title: str | None = None,
    save_path: str | Path | None = None,
    show: bool = False,
) -> Figure:
    """Plot a single Normal beat overlaid with a single Arrhythmic (PVC) beat."""
    normal_sample, normal_sym = entry.annotated_r_peaks[normal_beat_idx]
    arr_sample, arr_sym = entry.annotated_r_peaks[arrhythmia_beat_idx]

    normal_seg = entry.extract_beat_window(normal_sample, window_samples=window_samples)
    arr_seg = entry.extract_beat_window(arr_sample, window_samples=window_samples)
    if normal_seg is None or arr_seg is None:
        raise ValueError(
            "One of the selected beats is too close to the signal boundary for the given window."
        )

    time_ms = (np.arange(-window_samples, window_samples) / entry.fs) * 1000.0

    fig, ax = plt.subplots(figsize=(9, 4.8))
    ax.plot(
        time_ms,
        normal_seg,
        color=NORMAL_COLOR,
        linewidth=1.8,
        label=f"Normal ({normal_sym}) — sample {normal_sample}",
    )
    ax.plot(
        time_ms,
        arr_seg,
        color=ARRHYTHMIA_COLOR,
        linewidth=1.8,
        label=f"PVC ({arr_sym}) — sample {arr_sample}",
    )
    ax.axvline(0.0, color="#666666", linestyle="--", linewidth=1.0, alpha=0.7, label="R-peak")
    ax.set_title(
        title or f"Single Beat Comparison — Record {entry.record_id} ({entry.lead_name})",
        fontweight="bold",
    )
    ax.set_xlabel("Time relative to R-peak (ms)")
    ax.set_ylabel(f"Amplitude ({entry.units})")
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="best")
    fig.tight_layout()

    return _finalize_figure(fig, save_path=save_path, show=show)


def plot_average_waveforms(
    comparison: RecordComparison,
    save_path: str | Path | None = None,
    show: bool = False,
) -> Figure:
    """Plot ensemble-averaged Normal vs. PVC waveforms with +/- 1 SD shaded bands."""
    normal_tpl = comparison.normal.template
    arr_tpl = comparison.arrhythmia.template

    fig, ax = plt.subplots(figsize=(9.5, 5.0))
    ax.plot(
        normal_tpl.time_ms,
        normal_tpl.mean,
        color=NORMAL_COLOR,
        linewidth=2.0,
        label=f"Normal ({normal_tpl.beat_type}, n={normal_tpl.count})",
    )
    ax.fill_between(
        normal_tpl.time_ms,
        normal_tpl.mean - normal_tpl.std,
        normal_tpl.mean + normal_tpl.std,
        color=NORMAL_COLOR,
        alpha=0.18,
    )

    ax.plot(
        arr_tpl.time_ms,
        arr_tpl.mean,
        color=ARRHYTHMIA_COLOR,
        linewidth=2.0,
        label=f"PVC ({arr_tpl.beat_type}, n={arr_tpl.count})",
    )
    ax.fill_between(
        arr_tpl.time_ms,
        arr_tpl.mean - arr_tpl.std,
        arr_tpl.mean + arr_tpl.std,
        color=ARRHYTHMIA_COLOR,
        alpha=0.18,
    )

    ax.axvline(0.0, color="#666666", linestyle="--", linewidth=1.0, alpha=0.7)
    ax.set_title(
        f"Average Beat Morphology (±1 SD) — Record {comparison.record_id} ({comparison.lead})",
        fontweight="bold",
    )
    ax.set_xlabel("Time relative to R-peak (ms)")
    ax.set_ylabel("Amplitude (mV)")
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="best")
    fig.tight_layout()

    return _finalize_figure(fig, save_path=save_path, show=show)


def plot_frequency_spectrum(
    comparison: RecordComparison,
    save_path: str | Path | None = None,
    show: bool = False,
) -> Figure:
    """Plot overlaid FFT magnitude spectra for averaged Normal and PVC waveforms."""
    n_fft = comparison.normal.fft
    a_fft = comparison.arrhythmia.fft

    fig, ax = plt.subplots(figsize=(9.5, 5.0))
    ax.plot(
        n_fft.frequencies_hz,
        n_fft.magnitudes,
        color=NORMAL_COLOR,
        linewidth=2.0,
        label=(
            f"Normal ({comparison.normal_symbol}) — "
            f"Peak {n_fft.peak_freq_hz:.1f} Hz, Centroid {n_fft.spectral_centroid_hz:.1f} Hz"
        ),
    )
    ax.plot(
        a_fft.frequencies_hz,
        a_fft.magnitudes,
        color=ARRHYTHMIA_COLOR,
        linewidth=2.0,
        label=(
            f"PVC ({comparison.arrhythmia_symbol}) — "
            f"Peak {a_fft.peak_freq_hz:.1f} Hz, Centroid {a_fft.spectral_centroid_hz:.1f} Hz"
        ),
    )
    ax.scatter(
        [n_fft.peak_freq_hz], [n_fft.peak_magnitude], color=NORMAL_COLOR, s=45, zorder=5
    )
    ax.scatter(
        [a_fft.peak_freq_hz], [a_fft.peak_magnitude], color=ARRHYTHMIA_COLOR, s=45, zorder=5
    )
    ax.set_title(
        f"FFT Magnitude Spectrum — Record {comparison.record_id} ({comparison.lead})",
        fontweight="bold",
    )
    ax.set_xlabel("Frequency (Hz)")
    ax.set_ylabel("Amplitude (mV)")
    ax.set_xlim(0, max(float(n_fft.frequencies_hz[-1]), float(a_fft.frequencies_hz[-1])))
    ax.grid(True, linestyle=":", alpha=0.6)
    ax.legend(loc="best")
    fig.tight_layout()

    return _finalize_figure(fig, save_path=save_path, show=show)


def plot_wavelet_scalogram_comparison(
    comparison: RecordComparison,
    save_path: str | Path | None = None,
    show: bool = False,
) -> Figure:
    """Plot side-by-side CWT scalograms for averaged Normal and PVC beats."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.0), sharey=True)
    _draw_cwt(
        axes[0],
        comparison.normal.cwt,
        f"CWT Scalogram ({comparison.normal.cwt.wavelet}) — Normal ({comparison.normal_symbol})",
        fig,
    )
    _draw_cwt(
        axes[1],
        comparison.arrhythmia.cwt,
        f"CWT Scalogram ({comparison.arrhythmia.cwt.wavelet}) — PVC ({comparison.arrhythmia_symbol})",
        fig,
    )
    fig.suptitle(
        f"Continuous Wavelet Transform Comparison — Record {comparison.record_id}",
        fontsize=13,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()

    return _finalize_figure(fig, save_path=save_path, show=show)


def plot_stft_spectrogram_comparison(
    comparison: RecordComparison,
    save_path: str | Path | None = None,
    show: bool = False,
) -> Figure:
    """Plot side-by-side STFT spectrograms for averaged Normal and PVC beats."""
    fig, axes = plt.subplots(1, 2, figsize=(13, 5.0), sharey=True)
    _draw_stft(
        axes[0],
        comparison.normal.stft,
        f"STFT Spectrogram — Normal ({comparison.normal_symbol})",
        fig,
    )
    _draw_stft(
        axes[1],
        comparison.arrhythmia.stft,
        f"STFT Spectrogram — PVC ({comparison.arrhythmia_symbol})",
        fig,
    )
    fig.suptitle(
        f"Short-Time Fourier Transform Comparison — Record {comparison.record_id}",
        fontsize=13,
        fontweight="bold",
        y=1.02,
    )
    fig.tight_layout()

    return _finalize_figure(fig, save_path=save_path, show=show)


def plot_comparison_dashboard(
    comparison: RecordComparison,
    save_path: str | Path | None = None,
    show: bool = False,
) -> Figure:
    """Generate a 2x3 dashboard summarizing morphology, FFT, CWT, and STFT."""
    fig, axes = plt.subplots(2, 3, figsize=(16.5, 9.2))

    # 1. Average Waveforms (+/- 1 SD)
    ax_wave = axes[0, 0]
    n_tpl = comparison.normal.template
    a_tpl = comparison.arrhythmia.template
    ax_wave.plot(
        n_tpl.time_ms,
        n_tpl.mean,
        color=NORMAL_COLOR,
        linewidth=2.0,
        label=f"Normal (n={n_tpl.count})",
    )
    ax_wave.fill_between(
        n_tpl.time_ms,
        n_tpl.mean - n_tpl.std,
        n_tpl.mean + n_tpl.std,
        color=NORMAL_COLOR,
        alpha=0.18,
    )
    ax_wave.plot(
        a_tpl.time_ms,
        a_tpl.mean,
        color=ARRHYTHMIA_COLOR,
        linewidth=2.0,
        label=f"PVC (n={a_tpl.count})",
    )
    ax_wave.fill_between(
        a_tpl.time_ms,
        a_tpl.mean - a_tpl.std,
        a_tpl.mean + a_tpl.std,
        color=ARRHYTHMIA_COLOR,
        alpha=0.18,
    )
    ax_wave.axvline(0.0, color="#666666", linestyle="--", linewidth=0.9, alpha=0.7)
    ax_wave.set_title("Average Beat Morphology (±1 SD)", fontweight="bold")
    ax_wave.set_xlabel("Time relative to R-peak (ms)")
    ax_wave.set_ylabel("Amplitude (mV)")
    ax_wave.grid(True, linestyle=":", alpha=0.6)
    ax_wave.legend(loc="best", fontsize=8)

    # 2. FFT Spectrum Overlay
    ax_fft = axes[1, 0]
    n_fft = comparison.normal.fft
    a_fft = comparison.arrhythmia.fft
    ax_fft.plot(
        n_fft.frequencies_hz,
        n_fft.magnitudes,
        color=NORMAL_COLOR,
        linewidth=2.0,
        label=f"Normal (Centroid: {n_fft.spectral_centroid_hz:.1f} Hz)",
    )
    ax_fft.plot(
        a_fft.frequencies_hz,
        a_fft.magnitudes,
        color=ARRHYTHMIA_COLOR,
        linewidth=2.0,
        label=f"PVC (Centroid: {a_fft.spectral_centroid_hz:.1f} Hz)",
    )
    ax_fft.set_title("FFT Magnitude Spectrum", fontweight="bold")
    ax_fft.set_xlabel("Frequency (Hz)")
    ax_fft.set_ylabel("Amplitude (mV)")
    ax_fft.grid(True, linestyle=":", alpha=0.6)
    ax_fft.legend(loc="best", fontsize=8)

    # 3 & 4. CWT Scalograms (Normal & PVC)
    _draw_cwt(axes[0, 1], comparison.normal.cwt, "CWT Scalogram — Normal", fig)
    _draw_cwt(axes[1, 1], comparison.arrhythmia.cwt, "CWT Scalogram — PVC", fig)

    # 5 & 6. STFT Spectrograms (Normal & PVC)
    _draw_stft(axes[0, 2], comparison.normal.stft, "STFT Spectrogram — Normal", fig)
    _draw_stft(axes[1, 2], comparison.arrhythmia.stft, "STFT Spectrogram — PVC", fig)

    fig.suptitle(
        f"ECG Time-Frequency Analysis Dashboard — MIT-BIH Record {comparison.record_id} "
        f"({comparison.lead}, fs={comparison.fs:.0f} Hz)",
        fontsize=14,
        fontweight="bold",
        y=0.995,
    )
    fig.tight_layout()

    return _finalize_figure(fig, save_path=save_path, show=show)
