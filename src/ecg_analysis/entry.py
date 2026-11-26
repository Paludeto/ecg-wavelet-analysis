"""MIT-BIH ECG record loader, QRS peak detector, and beat extractor."""

from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import wfdb
from wfdb import processing

DEFAULT_DB_DIR = Path(__file__).resolve().parent.parent.parent / "db"

# Canonical 48 records of the PhysioNet MIT-BIH Arrhythmia Database.
MITDB_RECORDS: tuple[str, ...] = (
    "100", "101", "102", "103", "104", "105", "106", "107",
    "108", "109", "111", "112", "113", "114", "115", "116",
    "117", "118", "119", "121", "122", "123", "124", "200",
    "201", "202", "203", "205", "207", "208", "209", "210",
    "212", "213", "214", "215", "217", "219", "220", "221",
    "222", "223", "228", "230", "231", "232", "233", "234",
)

# Standard MIT-BIH Arrhythmia Database beat annotation symbols (excluding non-beat rhythm/noise markers).
BEAT_ANNOTATIONS: dict[str, str] = {
    "N": "Normal beat",
    "L": "Left bundle branch block beat",
    "R": "Right bundle branch block beat",
    "B": "Bundle branch block beat",
    "A": "Atrial premature beat",
    "a": "Aberrated atrial premature beat",
    "J": "Nodal (junctional) premature beat",
    "S": "Supraventricular premature beat",
    "V": "Premature ventricular contraction (PVC)",
    "r": "R-on-T premature ventricular contraction",
    "F": "Fusion of ventricular and normal beat",
    "e": "Atrial escape beat",
    "j": "Nodal (junctional) escape beat",
    "n": "Supraventricular escape beat",
    "E": "Ventricular escape beat",
    "/": "Paced beat",
    "f": "Fusion of paced and normal beat",
    "Q": "Unclassifiable beat",
}


@dataclass(frozen=True)
class BeatTemplate:
    """Ensemble-averaged ECG beat waveform and dispersion statistics."""

    beat_type: str
    mean: np.ndarray
    std: np.ndarray
    count: int
    window_samples: int
    fs: float

    @property
    def sample_offsets(self) -> np.ndarray:
        """Sample indices relative to the R-peak (0)."""
        return np.arange(-self.window_samples, self.window_samples)

    @property
    def time_ms(self) -> np.ndarray:
        """Time axis in milliseconds relative to the R-peak (0 ms)."""
        return (self.sample_offsets / self.fs) * 1000.0

    @property
    def time_s(self) -> np.ndarray:
        """Time axis in seconds relative to the R-peak (0 s)."""
        return self.sample_offsets / self.fs


def is_record_downloaded(record_id: int | str, db_dir: str | Path | None = None) -> bool:
    """Return ``True`` if ``.hea``, ``.dat``, and ``.atr`` files exist locally."""
    directory = Path(db_dir) if db_dir is not None else DEFAULT_DB_DIR
    rec = str(record_id)
    return all((directory / f"{rec}{ext}").is_file() for ext in (".hea", ".dat", ".atr"))


def download_records(
    records: Sequence[int | str] | str = "all",
    db_dir: str | Path | None = None,
    overwrite: bool = False,
) -> list[str]:
    """Download MIT-BIH Arrhythmia Database records from PhysioNet into ``db_dir``.

    Only the required ``.hea``, ``.dat``, and ``.atr`` files are fetched.

    Args:
        records: List of record IDs (e.g., ``["100", "200"]``) or ``"all"`` for all 48
            MIT-BIH records.
        db_dir: Destination directory (defaults to ``db/`` at the repository root).
        overwrite: Re-download records even if they already exist locally.

    Returns:
        List of record IDs that were downloaded during this call.
    """
    target_dir = Path(db_dir) if db_dir is not None else DEFAULT_DB_DIR
    target_dir.mkdir(parents=True, exist_ok=True)

    if isinstance(records, str):
        requested = list(MITDB_RECORDS) if records.lower() == "all" else [records]
    else:
        normalized = [str(r) for r in records]
        requested = (
            list(MITDB_RECORDS)
            if any(r.lower() == "all" for r in normalized)
            else normalized
        )

    to_fetch = (
        requested
        if overwrite
        else [rec for rec in requested if not is_record_downloaded(rec, target_dir)]
    )

    if not to_fetch:
        return []

    wfdb.dl_database(
        "mitdb",
        dl_dir=str(target_dir),
        records=to_fetch,
        annotators=["atr"],
        keep_subdirs=False,
        overwrite=overwrite,
    )
    return to_fetch


def list_available_records(db_dir: str | Path | None = None) -> list[str]:
    """Return sorted MIT-BIH record IDs currently cached in ``db_dir``."""
    directory = Path(db_dir) if db_dir is not None else DEFAULT_DB_DIR
    if not directory.exists():
        return []

    return sorted(
        p.stem for p in directory.glob("*.hea") if is_record_downloaded(p.stem, directory)
    )


class ECGEntry:
    """Loads a MIT-BIH ECG record, detects/aligns R-peaks, and extracts annotated beats.

    Args:
        record_id: Record identifier (e.g., ``200`` or ``"200"``).
        db_dir: Directory containing MIT-BIH ``.dat``, ``.hea``, and ``.atr`` files.
            Defaults to the repository's ``db/`` folder.
        channel: ECG lead channel index to load (default ``0``).
        tolerance_ms: Maximum time distance (in milliseconds) when matching XQRS-detected
            R-peaks to PhysioNet ``.atr`` reference annotations. Defaults to ``50.0`` ms
            (18 samples at 360 Hz).
        use_reference_annotations: If ``True``, use reference ``.atr`` beat sample positions
            directly instead of running XQRS peak detection.
        download: If ``True`` (default), automatically download missing records from
            PhysioNet ``mitdb`` into ``db_dir``.
    """

    def __init__(
        self,
        record_id: int | str,
        db_dir: str | Path | None = None,
        channel: int = 0,
        tolerance_ms: float = 50.0,
        use_reference_annotations: bool = False,
        download: bool = True,
    ) -> None:
        if tolerance_ms < 0:
            raise ValueError("tolerance_ms must be non-negative.")

        self._record_id = str(record_id)
        self._db_dir = Path(db_dir) if db_dir is not None else DEFAULT_DB_DIR
        self._channel = channel
        self._tolerance_ms = float(tolerance_ms)
        self._use_reference_annotations = use_reference_annotations

        self._load_data(download=download)
        self._detect_peaks()
        self._annotate_peaks()

    @property
    def record_id(self) -> str:
        return self._record_id

    @property
    def fs(self) -> float:
        return float(self._record.fs)

    @property
    def lead_name(self) -> str:
        return str(self._record.sig_name[0])

    @property
    def units(self) -> str:
        return str(self._record.units[0])

    @property
    def signal_mv(self) -> np.ndarray:
        return self._signal_mv

    @property
    def sample_indices(self) -> np.ndarray:
        return self._sample_indices

    @property
    def r_peaks_indices(self) -> np.ndarray:
        return self._r_peaks_indices

    @property
    def annotated_r_peaks(self) -> list[tuple[int, str]]:
        return list(self._annotated_r_peaks)

    @property
    def reference_beat_count(self) -> int:
        return self._reference_beat_count

    @property
    def match_rate(self) -> float:
        """Fraction of reference beat annotations matched to detected R-peaks."""
        if self._reference_beat_count == 0:
            return 0.0
        return len(self._annotated_r_peaks) / self._reference_beat_count

    @property
    def annotation_counts(self) -> dict[str, int]:
        """Count of matched beats per annotation symbol."""
        counts = Counter(symbol for _, symbol in self._annotated_r_peaks)
        return dict(counts.most_common())

    def _load_data(self, download: bool = True) -> None:
        record_path = self._db_dir / self._record_id

        if not is_record_downloaded(self._record_id, self._db_dir) and download:
            download_records([self._record_id], db_dir=self._db_dir)

        try:
            self._record = wfdb.rdrecord(str(record_path), channels=[self._channel])
            self._ann = wfdb.rdann(str(record_path), extension="atr")
        except FileNotFoundError as exc:
            raise FileNotFoundError(
                f"Record '{self._record_id}' was not found in '{self._db_dir}'. "
                "Run with automatic download enabled (default) or fetch it with "
                f"`python src/main.py --download-only --records {self._record_id}`."
            ) from exc

        self._signal_mv = np.asarray(self._record.p_signal[:, 0], dtype=np.float64)
        self._sample_indices = np.arange(self._record.sig_len, dtype=np.int64)

    def _get_reference_beats(self) -> tuple[np.ndarray, list[str]]:
        samples: list[int] = []
        symbols: list[str] = []
        for sample, symbol in zip(self._ann.sample, self._ann.symbol):
            if symbol in BEAT_ANNOTATIONS:
                samples.append(int(sample))
                symbols.append(str(symbol))
        return np.asarray(samples, dtype=np.int64), symbols

    def _detect_peaks(self) -> None:
        ref_samples, _ = self._get_reference_beats()
        self._reference_beat_count = len(ref_samples)

        if self._use_reference_annotations:
            self._r_peaks_indices = ref_samples.copy()
            return

        detector = processing.XQRS(self._signal_mv, fs=self.fs)
        detector.detect(verbose=False)
        self._r_peaks_indices = np.asarray(detector.qrs_inds, dtype=np.int64)

    def _annotate_peaks(self) -> None:
        ref_samples, ref_symbols = self._get_reference_beats()

        if self._use_reference_annotations:
            self._annotated_r_peaks = [
                (int(sample), symbol) for sample, symbol in zip(ref_samples, ref_symbols)
            ]
            return

        if len(ref_samples) == 0 or len(self._r_peaks_indices) == 0:
            self._annotated_r_peaks = []
            return

        tolerance_samples = max(1, int(round((self._tolerance_ms / 1000.0) * self.fs)))

        # Greedy one-to-one matching by smallest sample distance within tolerance.
        candidates: list[tuple[int, int, int]] = []
        for peak_pos, peak_sample in enumerate(self._r_peaks_indices):
            insert_idx = int(np.searchsorted(ref_samples, peak_sample))
            for ref_idx in (insert_idx - 1, insert_idx):
                if 0 <= ref_idx < len(ref_samples):
                    dist = abs(int(peak_sample) - int(ref_samples[ref_idx]))
                    if dist <= tolerance_samples:
                        candidates.append((dist, peak_pos, ref_idx))

        candidates.sort(key=lambda item: item[0])

        used_peaks: set[int] = set()
        used_refs: set[int] = set()
        matched: list[tuple[int, str]] = []

        for _, peak_pos, ref_idx in candidates:
            if peak_pos in used_peaks or ref_idx in used_refs:
                continue
            used_peaks.add(peak_pos)
            used_refs.add(ref_idx)
            matched.append((int(self._r_peaks_indices[peak_pos]), ref_symbols[ref_idx]))

        matched.sort(key=lambda item: item[0])
        self._annotated_r_peaks = matched

    def build_annotation_table(self) -> dict[str, list[int]]:
        """Map each beat annotation symbol to the list of sample indices where it occurs."""
        table: dict[str, list[int]] = {}
        for sample_idx, symbol in self._annotated_r_peaks:
            table.setdefault(symbol, []).append(sample_idx)
        return table

    def get_beats_by_annotation(self, beat_type: str) -> list[int]:
        """Return indices into ``annotated_r_peaks`` matching ``beat_type``."""
        return [
            idx
            for idx, (_, symbol) in enumerate(self._annotated_r_peaks)
            if symbol == beat_type
        ]

    def extract_beat_window(
        self, sample_idx: int, window_samples: int = 100
    ) -> np.ndarray | None:
        """Extract a centered window ``[sample_idx - window, sample_idx + window)``.

        Returns ``None`` if the requested window extends beyond the signal boundaries.
        """
        if window_samples <= 0:
            raise ValueError("window_samples must be positive.")

        start = sample_idx - window_samples
        end = sample_idx + window_samples
        if start < 0 or end > len(self._signal_mv):
            return None
        return self._signal_mv[start:end].copy()

    def extract_beats(self, beat_type: str, window_samples: int = 100) -> np.ndarray:
        """Return a 2D array of shape ``(n_beats, 2 * window_samples)`` for ``beat_type``."""
        table = self.build_annotation_table()
        locations = table.get(beat_type, [])

        windows: list[np.ndarray] = []
        for sample_idx in locations:
            segment = self.extract_beat_window(sample_idx, window_samples=window_samples)
            if segment is not None:
                windows.append(segment)

        if not windows:
            return np.empty((0, 2 * window_samples), dtype=np.float64)
        return np.vstack(windows)

    def calculate_average_beat(
        self, beat_type: str, window_samples: int = 100
    ) -> BeatTemplate | None:
        """Compute the ensemble-averaged waveform and standard deviation for ``beat_type``."""
        beats = self.extract_beats(beat_type=beat_type, window_samples=window_samples)
        if beats.shape[0] == 0:
            return None

        return BeatTemplate(
            beat_type=beat_type,
            mean=np.mean(beats, axis=0),
            std=np.std(beats, axis=0),
            count=int(beats.shape[0]),
            window_samples=window_samples,
            fs=self.fs,
        )

    def first_valid_beat_index(
        self, beat_type: str, window_samples: int = 100
    ) -> int | None:
        """Return the first ``annotated_r_peaks`` index of ``beat_type`` with a valid window."""
        for beat_idx in self.get_beats_by_annotation(beat_type):
            sample_idx = self._annotated_r_peaks[beat_idx][0]
            if self.extract_beat_window(sample_idx, window_samples=window_samples) is not None:
                return beat_idx
        return None

    def summary(self) -> dict[str, Any]:
        """Return structured metadata and beat matching summary for this record."""
        return {
            "record_id": self._record_id,
            "fs_hz": self.fs,
            "duration_s": round(len(self._signal_mv) / self.fs, 2),
            "num_samples": int(len(self._signal_mv)),
            "lead": self.lead_name,
            "units": self.units,
            "detection_mode": "reference" if self._use_reference_annotations else "xqrs",
            "tolerance_ms": self._tolerance_ms,
            "detected_peaks": int(len(self._r_peaks_indices)),
            "reference_beats": int(self._reference_beat_count),
            "matched_beats": int(len(self._annotated_r_peaks)),
            "match_rate": round(self.match_rate, 4),
            "annotation_counts": self.annotation_counts,
        }
