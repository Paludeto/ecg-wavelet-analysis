"""Unit tests for MIT-BIH record loading, QRS matching, and beat extraction."""

from __future__ import annotations

import numpy as np
import pytest

from ecg_analysis.entry import DEFAULT_DB_DIR, ECGEntry, list_available_records


def test_list_available_records_finds_mitdb() -> None:
    records = list_available_records(DEFAULT_DB_DIR)
    assert len(records) == 48
    assert "100" in records
    assert "200" in records
    assert "221" in records


def test_missing_record_raises_file_not_found() -> None:
    with pytest.raises(FileNotFoundError, match="was not found"):
        ECGEntry(99999, db_dir=DEFAULT_DB_DIR)


def test_negative_tolerance_raises_value_error() -> None:
    with pytest.raises(ValueError, match="non-negative"):
        ECGEntry(200, db_dir=DEFAULT_DB_DIR, tolerance_ms=-5.0)


def test_reference_annotation_mode_has_full_match_rate() -> None:
    entry = ECGEntry(200, db_dir=DEFAULT_DB_DIR, use_reference_annotations=True)
    assert entry.record_id == "200"
    assert entry.fs == 360.0
    assert entry.match_rate == 1.0
    counts = entry.annotation_counts
    assert counts["N"] > 1500
    assert counts["V"] > 700


def test_xqrs_tolerance_matching_achieves_high_match_rate() -> None:
    entry = ECGEntry(200, db_dir=DEFAULT_DB_DIR, tolerance_ms=50.0)
    assert entry.match_rate > 0.90
    counts = entry.annotation_counts
    assert counts["N"] > 1500
    assert counts["V"] > 600


def test_extract_beat_window_boundary_and_validation() -> None:
    entry = ECGEntry(100, db_dir=DEFAULT_DB_DIR, use_reference_annotations=True)

    assert entry.extract_beat_window(10, window_samples=100) is None
    assert entry.extract_beat_window(len(entry.signal_mv) - 10, window_samples=100) is None

    valid = entry.extract_beat_window(500, window_samples=120)
    assert valid is not None
    assert valid.shape == (240,)

    with pytest.raises(ValueError, match="positive"):
        entry.extract_beat_window(500, window_samples=0)


def test_calculate_average_beat_returns_consistent_template() -> None:
    entry = ECGEntry(200, db_dir=DEFAULT_DB_DIR, use_reference_annotations=True)
    template = entry.calculate_average_beat("V", window_samples=80)

    assert template is not None
    assert template.beat_type == "V"
    assert template.mean.shape == (160,)
    assert template.std.shape == (160,)
    assert template.count > 700
    assert np.all(template.std >= 0.0)
    assert template.sample_offsets[80] == 0
    assert template.time_ms[80] == pytest.approx(0.0)


def test_calculate_average_beat_returns_none_for_absent_symbol() -> None:
    entry = ECGEntry(100, db_dir=DEFAULT_DB_DIR, use_reference_annotations=True)
    assert entry.calculate_average_beat("Z") is None
