"""Command-line interface for running comparative ECG Normal vs. PVC analyses."""

from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path
from typing import Sequence

import matplotlib

from ecg_analysis.analysis import RecordComparison, compare_record
from ecg_analysis.entry import (
    DEFAULT_DB_DIR,
    MITDB_RECORDS,
    ECGEntry,
    download_records,
    list_available_records,
)
from ecg_analysis.plotting import (
    plot_average_waveforms,
    plot_comparison_dashboard,
    plot_frequency_spectrum,
    plot_single_beat_comparison,
    plot_stft_spectrogram_comparison,
    plot_wavelet_scalogram_comparison,
)

DEFAULT_RECORDS = ["100", "200", "201", "221"]


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="ecg-analysis",
        description=(
            "Comparative time-frequency analysis of Normal ECG beats vs. "
            "Premature Ventricular Contractions (PVCs) on the MIT-BIH Arrhythmia Database."
        ),
    )
    parser.add_argument(
        "--records",
        nargs="+",
        default=DEFAULT_RECORDS,
        help=(
            f"MIT-BIH record IDs to analyze or download, or 'all' for all 48 records "
            f"(default: {' '.join(DEFAULT_RECORDS)})."
        ),
    )
    parser.add_argument(
        "--db-dir",
        type=Path,
        default=DEFAULT_DB_DIR,
        help="Path to the local MIT-BIH database directory (default: db/).",
    )
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=Path("results"),
        help="Directory where figures and metric summaries will be saved (default: results/).",
    )
    parser.add_argument(
        "--window",
        type=int,
        default=100,
        help="Half-window size in samples around each R-peak (default: 100, i.e., 200 samples total).",
    )
    parser.add_argument(
        "--tolerance-ms",
        type=float,
        default=50.0,
        help="XQRS-to-annotation matching tolerance in milliseconds (default: 50.0).",
    )
    parser.add_argument(
        "--wavelet",
        type=str,
        default="morl",
        help="Mother wavelet name for CWT (default: morl).",
    )
    parser.add_argument(
        "--max-freq-fft",
        type=float,
        default=60.0,
        help="Upper frequency limit in Hz for FFT and STFT plots (default: 60.0).",
    )
    parser.add_argument(
        "--max-freq-cwt",
        type=float,
        default=50.0,
        help="Upper frequency limit in Hz for CWT scalogram (default: 50.0).",
    )
    parser.add_argument(
        "--normal-symbol",
        type=str,
        default="N",
        help="MIT-BIH annotation symbol for regular beats (default: N).",
    )
    parser.add_argument(
        "--arrhythmia-symbol",
        type=str,
        default="V",
        help="MIT-BIH annotation symbol for arrhythmic beats (default: V for PVC).",
    )
    parser.add_argument(
        "--use-reference",
        action="store_true",
        help="Use PhysioNet .atr reference positions directly instead of XQRS R-peak detection.",
    )
    parser.add_argument(
        "--download-only",
        action="store_true",
        help="Download the requested --records from PhysioNet into --db-dir and exit.",
    )
    parser.add_argument(
        "--no-download",
        action="store_true",
        help="Disable automatic PhysioNet download when a record is missing locally.",
    )
    parser.add_argument(
        "--overwrite-db",
        action="store_true",
        help="Re-download existing records when used with --download-only.",
    )
    parser.add_argument(
        "--show",
        action="store_true",
        help="Display figures interactively in addition to saving them.",
    )
    parser.add_argument(
        "--no-save",
        action="store_true",
        help="Do not write output figures or summary files to disk.",
    )
    parser.add_argument(
        "--list-records",
        action="store_true",
        help="List available records in --db-dir with Normal (N) and PVC (V) beat counts, then exit.",
    )
    return parser


def _write_csv_summary(comparisons: list[RecordComparison], csv_path: Path) -> None:
    csv_path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = [
        "record_id",
        "lead",
        "fs_hz",
        "xqrs_match_rate",
        "normal_count",
        "pvc_count",
        "normal_p2p_mv",
        "pvc_p2p_mv",
        "normal_fft_peak_hz",
        "pvc_fft_peak_hz",
        "normal_fft_centroid_hz",
        "pvc_fft_centroid_hz",
        "normal_low_band_lt10hz",
        "pvc_low_band_lt10hz",
        "normal_cwt_peak_hz",
        "pvc_cwt_peak_hz",
        "normal_cwt_peak_mag",
        "pvc_cwt_peak_mag",
        "normal_stft_peak_hz",
        "pvc_stft_peak_hz",
    ]

    with csv_path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fieldnames)
        writer.writeheader()
        for comp in comparisons:
            writer.writerow(
                {
                    "record_id": comp.record_id,
                    "lead": comp.lead,
                    "fs_hz": comp.fs,
                    "xqrs_match_rate": comp.record_summary["match_rate"],
                    "normal_count": comp.normal.template.count,
                    "pvc_count": comp.arrhythmia.template.count,
                    "normal_p2p_mv": round(comp.normal.morphology.peak_to_peak_mv, 4),
                    "pvc_p2p_mv": round(comp.arrhythmia.morphology.peak_to_peak_mv, 4),
                    "normal_fft_peak_hz": round(comp.normal.fft.peak_freq_hz, 3),
                    "pvc_fft_peak_hz": round(comp.arrhythmia.fft.peak_freq_hz, 3),
                    "normal_fft_centroid_hz": round(comp.normal.fft.spectral_centroid_hz, 3),
                    "pvc_fft_centroid_hz": round(comp.arrhythmia.fft.spectral_centroid_hz, 3),
                    "normal_low_band_lt10hz": round(comp.normal.fft.low_band_energy_ratio, 4),
                    "pvc_low_band_lt10hz": round(comp.arrhythmia.fft.low_band_energy_ratio, 4),
                    "normal_cwt_peak_hz": round(comp.normal.cwt.peak_freq_hz, 3),
                    "pvc_cwt_peak_hz": round(comp.arrhythmia.cwt.peak_freq_hz, 3),
                    "normal_cwt_peak_mag": round(comp.normal.cwt.peak_magnitude, 4),
                    "pvc_cwt_peak_mag": round(comp.arrhythmia.cwt.peak_magnitude, 4),
                    "normal_stft_peak_hz": round(comp.normal.stft.peak_freq_hz, 3),
                    "pvc_stft_peak_hz": round(comp.arrhythmia.stft.peak_freq_hz, 3),
                }
            )


def _print_available_records(db_dir: Path, normal_symbol: str, arrhythmia_symbol: str) -> None:
    records = list_available_records(db_dir)
    if not records:
        print(f"No MIT-BIH records are cached locally in '{db_dir}'.")
        print(f"Official MIT-BIH records ({len(MITDB_RECORDS)} total): {', '.join(MITDB_RECORDS)}")
        print("Download default records: python src/main.py --download-only")
        print("Download full database:   python src/main.py --download-only --records all")
        return

    print(
        f"Found {len(records)}/{len(MITDB_RECORDS)} MIT-BIH records cached locally in '{db_dir}':"
    )
    print(f"{'Record':<8} {'Lead':<8} {'Total Beats':>12} {normal_symbol:>10} {arrhythmia_symbol:>10}")
    print("-" * 54)
    for rec_id in records:
        entry = ECGEntry(
            rec_id,
            db_dir=db_dir,
            use_reference_annotations=True,
            download=False,
        )
        counts = entry.annotation_counts
        print(
            f"{rec_id:<8} {entry.lead_name:<8} {entry.reference_beat_count:>12} "
            f"{counts.get(normal_symbol, 0):>10} {counts.get(arrhythmia_symbol, 0):>10}"
        )


def _print_comparison_table(comparisons: list[RecordComparison]) -> None:
    print()
    print(
        f"{'Record':<8} {'N':>6} {'PVC':>6} {'Match%':>8} "
        f"{'FFT Cent (N/V Hz)':>19} {'<10Hz E (N/V)':>16} "
        f"{'CWT Peak (N/V Hz)':>19} {'CWT Mag (N/V)':>15}"
    )
    print("-" * 105)
    for comp in comparisons:
        n_a = comp.normal
        v_a = comp.arrhythmia
        fft_col = f"{n_a.fft.spectral_centroid_hz:5.2f} / {v_a.fft.spectral_centroid_hz:5.2f}"
        low_col = (
            f"{n_a.fft.low_band_energy_ratio * 100:4.1f}% / "
            f"{v_a.fft.low_band_energy_ratio * 100:4.1f}%"
        )
        cwt_freq_col = f"{n_a.cwt.peak_freq_hz:5.2f} / {v_a.cwt.peak_freq_hz:5.2f}"
        cwt_mag_col = f"{n_a.cwt.peak_magnitude:5.2f} / {v_a.cwt.peak_magnitude:5.2f}"
        print(
            f"{comp.record_id:<8} "
            f"{n_a.template.count:>6} {v_a.template.count:>6} "
            f"{comp.record_summary['match_rate'] * 100:>7.1f}% "
            f"{fft_col:>19} {low_col:>16} {cwt_freq_col:>19} {cwt_mag_col:>15}"
        )
    print()


def _resolve_records(records_arg: Sequence[str]) -> list[str]:
    if any(r.lower() == "all" for r in records_arg):
        return list(MITDB_RECORDS)
    return list(records_arg)


def main(argv: Sequence[str] | None = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)

    if args.list_records:
        _print_available_records(args.db_dir, args.normal_symbol, args.arrhythmia_symbol)
        return 0

    target_records = _resolve_records(args.records)

    if args.download_only:
        fetched = download_records(
            records=target_records,
            db_dir=args.db_dir,
            overwrite=args.overwrite_db,
        )
        if fetched:
            print(f"Downloaded {len(fetched)} record(s) to '{args.db_dir.resolve()}': {', '.join(fetched)}")
        else:
            print(f"All {len(target_records)} requested record(s) are already cached in '{args.db_dir.resolve()}'.")
        return 0

    if not args.show:
        matplotlib.use("Agg", force=True)

    import matplotlib.pyplot as plt

    comparisons: list[RecordComparison] = []
    skipped: list[tuple[str, str]] = []

    for rec_id in target_records:
        try:
            entry = ECGEntry(
                record_id=rec_id,
                db_dir=args.db_dir,
                tolerance_ms=args.tolerance_ms,
                use_reference_annotations=args.use_reference,
                download=not args.no_download,
            )
            comp = compare_record(
                entry,
                normal_symbol=args.normal_symbol,
                arrhythmia_symbol=args.arrhythmia_symbol,
                window_samples=args.window,
                wavelet=args.wavelet,
                max_freq_fft=args.max_freq_fft,
                max_freq_cwt=args.max_freq_cwt,
                max_freq_stft=args.max_freq_fft,
            )
        except (FileNotFoundError, ValueError) as exc:
            skipped.append((str(rec_id), str(exc)))
            print(f"[SKIP] Record {rec_id}: {exc}")
            continue

        comparisons.append(comp)

        rec_out = None if args.no_save else (args.output_dir / f"record_{comp.record_id}")

        figs = []
        first_normal = entry.first_valid_beat_index(args.normal_symbol, window_samples=args.window)
        first_arr = entry.first_valid_beat_index(args.arrhythmia_symbol, window_samples=args.window)
        if first_normal is not None and first_arr is not None:
            figs.append(
                plot_single_beat_comparison(
                    entry,
                    normal_beat_idx=first_normal,
                    arrhythmia_beat_idx=first_arr,
                    window_samples=args.window,
                    save_path=None if rec_out is None else rec_out / "single_beat_comparison.png",
                    show=False,
                )
            )

        figs.extend(
            [
                plot_average_waveforms(
                    comp,
                    save_path=None if rec_out is None else rec_out / "average_waveforms.png",
                    show=False,
                ),
                plot_frequency_spectrum(
                    comp,
                    save_path=None if rec_out is None else rec_out / "fft_spectrum.png",
                    show=False,
                ),
                plot_wavelet_scalogram_comparison(
                    comp,
                    save_path=None if rec_out is None else rec_out / "cwt_scalogram.png",
                    show=False,
                ),
                plot_stft_spectrogram_comparison(
                    comp,
                    save_path=None if rec_out is None else rec_out / "stft_spectrogram.png",
                    show=False,
                ),
                plot_comparison_dashboard(
                    comp,
                    save_path=None if rec_out is None else rec_out / "dashboard.png",
                    show=False,
                ),
            ]
        )

        if not args.show:
            for fig in figs:
                plt.close(fig)

    if comparisons:
        _print_comparison_table(comparisons)

        if not args.no_save:
            args.output_dir.mkdir(parents=True, exist_ok=True)
            json_path = args.output_dir / "metrics_summary.json"
            csv_path = args.output_dir / "metrics_summary.csv"
            json_path.write_text(
                json.dumps([c.to_dict() for c in comparisons], indent=2),
                encoding="utf-8",
            )
            _write_csv_summary(comparisons, csv_path)
            print(f"Saved figures and metrics to: {args.output_dir.resolve()}")

        if args.show:
            plt.show()

    return 0 if comparisons else 1


if __name__ == "__main__":
    raise SystemExit(main())
