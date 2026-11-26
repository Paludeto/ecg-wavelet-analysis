"""Unit tests for WFDB loading, downloading, QRS matching, and beat extraction."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
import wfdb

from ecg_analysis.entry import (
    DEFAULT_DB_DIR,
    MITDB_RECORDS,
    ECGEntry,
    download_records,
    is_record_downloaded,
    list_available_records,
)


def test_list_available_records_finds_synthetic_record(synthetic_db_dir: Path) -> None:
    records = list_available_records(synthetic_db_dir)
    assert records == ["900"]
    assert is_record_downloaded("900", synthetic_db_dir)
    assert not is_record_downloaded("999", synthetic_db_dir)


def test_missing_record_raises_file_not_found_when_download_disabled(tmp_path: Path) -> None:
    with pytest.raises(FileNotFoundError, match="was not found"):
        ECGEntry(99999, db_dir=tmp_path, download=False)


def test_negative_tolerance_raises_value_error(synthetic_db_dir: Path) -> None:
    with pytest.raises(ValueError, match="non-negative"):
        ECGEntry(900, db_dir=synthetic_db_dir, tolerance_ms=-5.0, download=False)


def test_reference_annotation_mode_has_full_match_rate(synthetic_db_dir: Path) -> None:
    entry = ECGEntry(
        900,
        db_dir=synthetic_db_dir,
        use_reference_annotations=True,
        download=False,
    )
    assert entry.record_id == "900"
    assert entry.fs == 360.0
    assert entry.match_rate == 1.0
    counts = entry.annotation_counts
    assert counts["N"] > 15
    assert counts["V"] >= 8


def test_xqrs_tolerance_matching_detects_synthetic_beats(synthetic_db_dir: Path) -> None:
    entry = ECGEntry(900, db_dir=synthetic_db_dir, tolerance_ms=50.0, download=False)
    assert entry.match_rate > 0.60
    assert entry.annotation_counts.get("N", 0) >= 40


def test_extract_beat_window_boundary_and_validation(synthetic_db_dir: Path) -> None:
    entry = ECGEntry(
        900,
        db_dir=synthetic_db_dir,
        use_reference_annotations=True,
        download=False,
    )

    assert entry.extract_beat_window(10, window_samples=100) is None
    assert entry.extract_beat_window(len(entry.signal_mv) - 10, window_samples=100) is None

    valid = entry.extract_beat_window(500, window_samples=120)
    assert valid is not None
    assert valid.shape == (240,)

    with pytest.raises(ValueError, match="positive"):
        entry.extract_beat_window(500, window_samples=0)


def test_calculate_average_beat_returns_consistent_template(synthetic_db_dir: Path) -> None:
    entry = ECGEntry(
        900,
        db_dir=synthetic_db_dir,
        use_reference_annotations=True,
        download=False,
    )
    template = entry.calculate_average_beat("V", window_samples=80)

    assert template is not None
    assert template.beat_type == "V"
    assert template.mean.shape == (160,)
    assert template.std.shape == (160,)
    assert template.count >= 8
    assert np.all(template.std >= 0.0)
    assert template.sample_offsets[80] == 0
    assert template.time_ms[80] == pytest.approx(0.0)


def test_calculate_average_beat_returns_none_for_absent_symbol(synthetic_db_dir: Path) -> None:
    entry = ECGEntry(
        900,
        db_dir=synthetic_db_dir,
        use_reference_annotations=True,
        download=False,
    )
    assert entry.calculate_average_beat("Z") is None


def test_download_records_invokes_wfdb_only_for_missing_records(
    monkeypatch: pytest.MonkeyPatch, tmp_path: Path
) -> None:
    calls: list[dict] = []

    def fake_dl_database(db_dir, dl_dir, records, annotators, keep_subdirs, overwrite):
        calls.append(
            {
                "db_dir": db_dir,
                "dl_dir": dl_dir,
                "records": list(records),
                "annotators": list(annotators),
                "keep_subdirs": keep_subdirs,
                "overwrite": overwrite,
            }
        )

    monkeypatch.setattr(wfdb, "dl_database", fake_dl_database)

    # Pre-create record 100 locally so only 200 should be requested.
    for ext in (".hea", ".dat", ".atr"):
        (tmp_path / f"100{ext}").write_bytes(b"placeholder")

    fetched = download_records(["100", "200"], db_dir=tmp_path)
    assert fetched == ["200"]
    assert len(calls) == 1
    assert calls[0]["db_dir"] == "mitdb"
    assert calls[0]["records"] == ["200"]
    assert calls[0]["annotators"] == ["atr"]
    assert calls[0]["keep_subdirs"] is False

    # Passing "all" expands to all 48 official MIT-BIH records (minus cached 100).
    fetched_all = download_records("all", db_dir=tmp_path)
    assert len(fetched_all) == len(MITDB_RECORDS) - 1
    assert "100" not in fetched_all


@pytest.mark.skipif(
    not is_record_downloaded("200", DEFAULT_DB_DIR),
    reason="MIT-BIH record 200 is not downloaded locally",
)
def test_mitdb_record_200_xqrs_match_rate() -> None:
    entry = ECGEntry(200, db_dir=DEFAULT_DB_DIR, tolerance_ms=50.0, download=False)
    assert entry.match_rate > 0.95
    assert entry.annotation_counts["N"] > 1500
    assert entry.annotation_counts["V"] > 700
