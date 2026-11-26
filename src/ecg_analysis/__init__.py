"""ECG time-frequency comparative analysis package (Normal vs. PVC beats)."""

from ecg_analysis.analysis import (
    BeatAnalysis,
    BeatTemplate,
    CWTResult,
    FFTResult,
    MorphologyMetrics,
    RecordComparison,
    STFTResult,
    analyze_beat_template,
    compare_record,
    compute_cwt,
    compute_fft,
    compute_morphology,
    compute_stft,
)
from ecg_analysis.entry import BEAT_ANNOTATIONS, ECGEntry, list_available_records
from ecg_analysis.plotting import (
    plot_average_waveforms,
    plot_comparison_dashboard,
    plot_frequency_spectrum,
    plot_single_beat_comparison,
    plot_stft_spectrogram_comparison,
    plot_wavelet_scalogram_comparison,
)

__all__ = [
    "BEAT_ANNOTATIONS",
    "BeatAnalysis",
    "BeatTemplate",
    "CWTResult",
    "ECGEntry",
    "FFTResult",
    "MorphologyMetrics",
    "RecordComparison",
    "STFTResult",
    "analyze_beat_template",
    "compare_record",
    "compute_cwt",
    "compute_fft",
    "compute_morphology",
    "compute_stft",
    "list_available_records",
    "plot_average_waveforms",
    "plot_comparison_dashboard",
    "plot_frequency_spectrum",
    "plot_single_beat_comparison",
    "plot_stft_spectrogram_comparison",
    "plot_wavelet_scalogram_comparison",
]
