<div align="center">

# ECG Time-Frequency Analysis: Normal Beats vs. PVCs

**Comparative Morphological and Spectral Characterization of Premature Ventricular Contractions via Continuous Wavelet Transform (CWT)**

[![Python](https://img.shields.io/badge/Python-3.10%2B-3776AB?logo=python&logoColor=white)](https://www.python.org/)
[![License: GPL v3](https://img.shields.io/badge/License-GPLv3-blue.svg)](LICENSE)
[![Dataset: MIT-BIH](https://img.shields.io/badge/Dataset-MIT--BIH%20Arrhythmia-2E7D32)](https://physionet.org/content/mitdb/)
[![Tests](https://img.shields.io/badge/Tests-pytest-0A9EDC?logo=pytest&logoColor=white)](#running-tests)

**English** · [Português (Brasil)](README.pt-BR.md)

</div>

---

<p align="center">
  <img src="docs/images/record_200_dashboard.png" alt="ECG Time-Frequency Analysis Dashboard — MIT-BIH Record 200" width="95%" />
</p>

## Overview

Cardiovascular diseases remain the leading cause of mortality worldwide, making accurate and early arrhythmia characterization from electrocardiogram (ECG) signals a vital biomedical engineering challenge.

This repository contains the signal processing pipeline, visualization tools, and quantitative results for the study **"Comparative Analysis Between Premature Ventricular Contractions and Regular Heartbeats via Wavelet Transform"**, developed for the **Linear Systems Analysis** course in the Computer Engineering program at **UTFPR – Apucarana**.

Using records from the **MIT-BIH Arrhythmia Database** (360 Hz), the project compares regular sinus beats (`N`) against Premature Ventricular Contractions (`V` / PVCs) across four complementary representations:

- **Time-Domain Morphology**: Ensemble-averaged beat waveforms with ±1 standard deviation envelopes and peak-to-peak / RMS / energy metrics.
- **Fast Fourier Transform (FFT)**: Global magnitude spectrum, spectral centroid, median frequency, and low-frequency energy concentration (<10 Hz).
- **Short-Time Fourier Transform (STFT)**: Fixed-window time-frequency power spectrogram (dB) highlighting the time-frequency resolution trade-off.
- **Continuous Wavelet Transform (CWT)**: Multi-resolution Morlet scalogram pinpointing exact peak frequency, magnitude, and timing relative to the R-peak.

---

## Key Features

- **Robust Beat Alignment**: Combines `wfdb`'s XQRS detector with greedy one-to-one nearest-neighbor matching (default ±50 ms tolerance) against PhysioNet `.atr` annotations, achieving 96%–100% beat recovery (plus an optional `--use-reference` mode).
- **Decoupled Signal Processing API**: Pure, testable functions (`compute_morphology`, `compute_fft`, `compute_stft`, `compute_cwt`, `compare_record`) cleanly separated from data loading and plotting.
- **Automated Reporting**: Generates publication-ready PNG figures (individual panels + 2×3 summary dashboard) alongside structured `metrics_summary.json` and `metrics_summary.csv` exports in `results/`.
- **On-Demand Dataset Download**: Raw MIT-BIH files are **not** bundled in Git; missing records are automatically downloaded from PhysioNet into `db/` on first run (or prefetched upfront via `--download-only`).
- **Tested & Maintainable**: Self-contained `pytest` unit and integration suite (no dataset required to run tests) verifying signal-processing accuracy, edge cases, plotting, and CLI execution.

---

## Methodology

```mermaid
flowchart LR
    A["MIT-BIH Record<br/>(.dat / .hea / .atr)"] --> B["QRS Detection (XQRS)<br/>& ±50 ms Annotation Matching"]
    B --> C["Beat Windowing<br/>(±100 samples ≈ 556 ms)"]
    C --> D["Ensemble Averaging<br/>(Normal 'N' vs. PVC 'V')"]
    D --> E["Morphology<br/>(P2P, RMS, Energy)"]
    D --> F["FFT Spectrum<br/>(0–60 Hz)"]
    D --> G["STFT Spectrogram<br/>(Hann, 0–60 Hz)"]
    D --> H["Morlet CWT Scalogram<br/>(Scales 1–127, 0–50 Hz)"]
    E & F & G & H --> I["Dashboards + JSON / CSV<br/>(results/)"]
```

1. **QRS Detection & Matching**: R-peaks are detected automatically via `wfdb.processing.XQRS` on Lead 0 (typically `MLII`) and matched one-to-one with PhysioNet beat annotations within ±50 ms (±18 samples at 360 Hz), filtering out non-beat rhythm/noise markers.
2. **Beat Segmentation & Averaging**: Each valid beat is extracted in a centered window around its R-peak (default ±100 samples = 200 samples ≈ 555.6 ms) and averaged by class (`N` vs. `V`) to suppress stochastic noise while preserving class morphology and ±1 SD variability.
3. **DC Removal & Spectral Transforms**: Mean-centered beat templates are analyzed via one-sided FFT (0–60 Hz), Hann-windowed STFT (`nperseg=64`, `noverlap=48`, floor-clamped dB scale), and Morlet CWT (`scales=1..127`, filtered to ≤50 Hz).

---

## Experimental Results

Default pipeline output across four representative MIT-BIH records (`python src/main.py`):

| Record | Lead | Matched Beats (N / PVC) | XQRS Match Rate | FFT Centroid N / PVC (Hz) | Energy <10 Hz N / PVC | CWT Peak Freq N / PVC (Hz) | CWT Peak Mag N / PVC |
| :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **100** | MLII | 2,237 / 1 | 100.0% | 13.63 / 4.82 | 38.4% / 89.7% | 17.21 / 2.48 | 1.84 / 6.05 |
| **200** | MLII | 1,742 / 822 | 99.8% | 9.32 / 3.84 | 61.9% / 95.2% | 9.75 / 2.87 | 2.00 / 4.64 |
| **201** | MLII | 1,624 / 197 | 96.1% | 8.39 / 6.83 | 69.4% / 82.1% | 6.80 / 3.36 | 1.63 / 1.81 |
| **221** | MLII | 2,030 / 354 | 98.2% | 9.20 / 3.33 | 63.4% / 96.0% | 9.75 / 2.73 | 2.20 / 4.32 |

### Key Takeaways

- **Downward Spectral Shift**: Because PVCs originate in the ventricles and conduct more slowly than Purkinje-fiber-mediated normal beats, their wider QRS complexes shift spectral energy sharply downward (FFT centroids drop from **8.4–13.6 Hz** to **3.3–6.8 Hz**).
- **Low-Frequency Energy Concentration**: **82%–96%** of PVC spectral energy resides below 10 Hz, compared to **38%–69%** for regular beats.
- **Superior Time-Frequency Localization with CWT**: Whereas STFT blurs either time or frequency due to its fixed window, the Morlet CWT resolves both the sharp higher-frequency QRS peak of normal beats (~7–17 Hz centered at 0 ms) and the strong, broader low-frequency ridge of PVCs (~2.5–3.4 Hz with up to 3.3× greater peak coefficient magnitude).

<p align="center">
  <img src="docs/images/record_200_cwt_scalogram.png" alt="Morlet CWT Scalogram Comparison — MIT-BIH Record 200" width="90%" />
</p>

---

## Project Structure

```text
ecg-wavelet-analysis/
├── db/                         # Auto-downloaded MIT-BIH records (gitignored; fetched from PhysioNet)
├── docs/
│   └── images/                 # Curated showcase figures for documentation
├── src/
│   ├── main.py                 # Convenience CLI entry point (python src/main.py)
│   └── ecg_analysis/
│       ├── __init__.py         # Public package API
│       ├── __main__.py         # Module runner (python -m ecg_analysis)
│       ├── entry.py            # ECGEntry loader, PhysioNet downloader, XQRS matching & windowing
│       ├── analysis.py         # Morphology, FFT, STFT, and CWT computations
│       ├── plotting.py         # Publication-ready Matplotlib figures and dashboard
│       └── cli.py              # Command-line interface & JSON/CSV export
├── tests/
│   ├── conftest.py             # Self-contained synthetic WFDB ECG test fixture
│   ├── test_entry.py           # Record loading, downloader, matching, and window tests
│   ├── test_analysis.py        # Synthetic & MIT-BIH spectral/time-frequency tests
│   └── test_plotting_and_cli.py# Headless rendering & CLI end-to-end tests
├── pyproject.toml              # Package metadata, console script, and pytest configuration
├── requirements.txt            # Direct runtime dependencies
├── README.md                   # English documentation (default)
├── README.pt-BR.md             # Portuguese documentation
└── LICENSE                     # GNU General Public License v3.0
```

---

## Getting Started

### Prerequisites

- **Python 3.10+**

### Installation

```bash
git clone https://github.com/Paludeto/ecg-wavelet-analysis.git
cd ecg-wavelet-analysis

# Create and activate a virtual environment (recommended)
python -m venv .venv
# Windows (PowerShell):
.venv\Scripts\Activate.ps1
# Linux / macOS:
source .venv/bin/activate

# Install runtime dependencies
pip install -r requirements.txt

# Or install in editable mode with dev/test tools (enables the `ecg-analysis` command)
pip install -e ".[dev]"
```

---

## Usage

### Command-Line Interface

Run the default comparative study (records `100`, `200`, `201`, and `221`). Missing records are automatically downloaded from PhysioNet into `db/` on first run, and all figures and metric reports are saved to `results/`:

```bash
python src/main.py
```

Other common commands:

```bash
# Download only the default 4 records into db/ without running analysis
python src/main.py --download-only

# Download all 48 MIT-BIH Arrhythmia Database records into db/
python src/main.py --download-only --records all

# Inspect locally cached MIT-BIH records and their Normal / PVC beat counts
python src/main.py --list-records

# Analyze specific records with a wider window and custom output directory
python src/main.py --records 106 119 200 208 233 --window 120 --output-dir results/high_pvc

# Display plots interactively in addition to saving them
python src/main.py --records 200 --show

# Run strictly offline (fail instead of downloading if a record is not in db/)
python src/main.py --records 200 --no-download

# Use PhysioNet .atr reference positions directly instead of XQRS
python src/main.py --records 200 221 --use-reference

# If installed via `pip install -e .`, you can invoke the console entry point directly:
ecg-analysis --records 200 221
```

#### CLI Options

| Flag | Default | Description |
| :--- | :--- | :--- |
| `--records` | `100 200 201 221` | One or more MIT-BIH record IDs, or `all` for all 48 records |
| `--db-dir` | `db` | Path to local MIT-BIH cache directory |
| `--output-dir` | `results` | Output directory for PNG figures, `metrics_summary.json`, and `metrics_summary.csv` |
| `--window` | `100` | Half-window size in samples around each R-peak (`2 * window` total) |
| `--tolerance-ms` | `50.0` | XQRS-to-annotation matching tolerance in milliseconds |
| `--wavelet` | `morl` | Mother wavelet for CWT (any continuous wavelet supported by PyWavelets) |
| `--max-freq-fft` | `60.0` | Upper frequency limit (Hz) for FFT and STFT analysis |
| `--max-freq-cwt` | `50.0` | Upper frequency limit (Hz) for CWT scalogram |
| `--normal-symbol` | `N` | Annotation symbol for regular beats |
| `--arrhythmia-symbol` | `V` | Annotation symbol for arrhythmic beats (PVC) |
| `--use-reference` | `False` | Use `.atr` reference positions directly instead of XQRS detection |
| `--download-only` | `False` | Download requested `--records` from PhysioNet into `--db-dir` and exit |
| `--no-download` | `False` | Disable automatic download from PhysioNet when records are missing locally |
| `--overwrite-db` | `False` | Re-download records even if already cached (with `--download-only`) |
| `--show` | `False` | Display generated plots interactively |
| `--no-save` | `False` | Print metrics without saving files to disk |
| `--list-records` | `False` | List locally cached records and beat counts, then exit |

### Python API

```python
from ecg_analysis import (
    ECGEntry,
    compare_record,
    plot_comparison_dashboard,
)

# Load MIT-BIH record 200 and compare Normal ('N') vs. PVC ('V') beats
entry = ECGEntry(200)
comparison = compare_record(entry, window_samples=100, wavelet="morl")

print(f"Normal CWT peak: {comparison.normal.cwt.peak_freq_hz:.2f} Hz")
print(f"PVC CWT peak:    {comparison.arrhythmia.cwt.peak_freq_hz:.2f} Hz")

# Save a 2x3 comparative dashboard
plot_comparison_dashboard(comparison, save_path="results/record_200_dashboard.png")
```

---

## Running Tests

```bash
pytest
```

The test suite covers MIT-BIH record loading, XQRS tolerance matching, boundary window handling, synthetic sine/burst verification for FFT/CWT/STFT, physiological validation on real ECG data, headless plotting, and end-to-end CLI output verification.

---

## Authors

- **Gabriel Paludeto** — [paludeto@alunos.utfpr.edu.br](mailto:paludeto@alunos.utfpr.edu.br)
- **Gabriel Oliveira de Jesus** — [gabrieljesus@alunos.utfpr.edu.br](mailto:gabrieljesus@alunos.utfpr.edu.br)
- **Julia Romanetto dos Santos** — [juliaromanetto@alunos.utfpr.edu.br](mailto:juliaromanetto@alunos.utfpr.edu.br)

## References

- Moody, G. B., & Mark, R. G. (2001). *The impact of the MIT-BIH Arrhythmia Database*. IEEE Engineering in Medicine and Biology Magazine, 20(3), 45–50. [PhysioNet MIT-BIH](https://physionet.org/content/mitdb/)
- Hall, J. E. (2017). *Guyton and Hall Textbook of Medical Physiology* (13th ed.). Elsevier.
- Reis, H. J. L., et al. (2013). *ECG: Manual Prático de Eletrocardiograma*. Atheneu.

## License

This project is licensed under the **GNU General Public License v3.0** — see the [LICENSE](LICENSE) file for details.
