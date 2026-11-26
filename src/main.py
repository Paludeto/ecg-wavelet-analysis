"""Entry point script for comparative ECG Normal vs. PVC analysis.

Usage:
    python src/main.py
    python src/main.py --download-only --records 100 200 201 221
    python src/main.py --download-only --records all
    python src/main.py --records 200 201 221 --output-dir results
    python src/main.py --list-records
"""

from __future__ import annotations

import sys
from pathlib import Path

# Ensure the local ``src/`` directory is importable when invoked as ``python src/main.py``.
_SRC_DIR = str(Path(__file__).resolve().parent)
if _SRC_DIR not in sys.path:
    sys.path.insert(0, _SRC_DIR)

from ecg_analysis import ECGEntry, compare_record  # noqa: E402, F401
from ecg_analysis.cli import main  # noqa: E402

if __name__ == "__main__":
    raise SystemExit(main())
