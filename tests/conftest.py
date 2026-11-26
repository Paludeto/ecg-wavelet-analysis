"""Shared pytest fixtures, including a self-contained synthetic WFDB ECG record."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import wfdb


@pytest.fixture(scope="session")
def synthetic_db_dir(tmp_path_factory: pytest.TempPathFactory) -> Path:
    """Create a synthetic 360 Hz MIT-BIH-style record ('900') with Normal and PVC beats."""
    db_dir = tmp_path_factory.mktemp("synthetic_mitdb")
    fs = 360
    duration_s = 60
    n_samples = fs * duration_s
    t = np.arange(n_samples, dtype=np.float64) / fs
    signal = np.zeros(n_samples, dtype=np.float64)

    beat_times_s = np.arange(1.0, duration_s - 1.0, 0.9)
    ann_samples: list[int] = []
    ann_symbols: list[str] = []

    for idx, beat_t in enumerate(beat_times_s):
        sample_pos = int(round(beat_t * fs))
        ann_samples.append(sample_pos)
        dt = t - beat_t

        if idx % 3 == 2:
            # Wide, lower-frequency PVC complex + inverted repolarization wave.
            ann_symbols.append("V")
            signal += 1.6 * np.exp(-0.5 * (dt / 0.032) ** 2)
            signal += -0.75 * np.exp(-0.5 * ((dt - 0.14) / 0.060) ** 2)
        else:
            # Narrow, higher-frequency Normal QRS spike + small T wave.
            ann_symbols.append("N")
            signal += 1.2 * np.exp(-0.5 * (dt / 0.011) ** 2)
            signal += -0.35 * np.exp(-0.5 * ((dt - 0.025) / 0.010) ** 2)
            signal += 0.22 * np.exp(-0.5 * ((dt - 0.19) / 0.035) ** 2)

    wfdb.wrsamp(
        record_name="900",
        fs=fs,
        units=["mV"],
        sig_name=["MLII"],
        p_signal=signal[:, np.newaxis],
        fmt=["16"],
        write_dir=str(db_dir),
    )
    wfdb.wrann(
        record_name="900",
        extension="atr",
        sample=np.asarray(ann_samples, dtype=np.int64),
        symbol=ann_symbols,
        fs=fs,
        write_dir=str(db_dir),
    )
    return db_dir
