"""Download and cache live spherical-codes.org /plain baselines and coordinates."""
from __future__ import annotations

import json
import urllib.request
from decimal import Decimal
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent
DATA_DIR = ROOT / "baselines"
PLAIN_PATH = DATA_DIR / "plain.txt"
META_PATH = DATA_DIR / "effective_baselines.json"


def sync_plain(force: bool = False) -> Path:
    DATA_DIR.mkdir(parents=True, exist_ok=True)
    if force or not PLAIN_PATH.exists():
        urllib.request.urlretrieve("https://spherical-codes.org/plain", PLAIN_PATH)
    return PLAIN_PATH


def load_effective_baselines(force_sync: bool = False) -> dict[int, dict[int, str]]:
    """Return effective_cos[D][N] = min_{N' >= N} cos_table(D, N') as exact string.

    This matches spherical-codes.org's acceptance criterion: a code at (D, N) is
    accepted iff its 12-decimal upward-rounded cosine is strictly less than
    effective_cos[D][N].
    """
    sync_plain(force=force_sync)
    raw: dict[int, dict[int, str]] = {}
    with open(PLAIN_PATH, "r", encoding="utf-8") as f:
        for line in f:
            s = line.strip()
            if not s:
                continue
            parts = s.split(",")
            if len(parts) < 3:
                continue
            d, n, cos_s = int(parts[0]), int(parts[1]), parts[2].strip()
            raw.setdefault(d, {})[n] = cos_s

    eff: dict[int, dict[int, str]] = {}
    for d, mp in raw.items():
        if not (3 <= d <= 32):
            continue
        eff_d: dict[int, str] = {}
        best_dec = Decimal("2")
        best_str = "2.000000000000"
        max_n = max(mp.keys())
        for n in range(max_n, 2 * d, -1):
            if n in mp:
                c = Decimal(mp[n])
                if c < best_dec:
                    best_dec = c
                    best_str = mp[n]
            eff_d[n] = best_str
        eff[d] = eff_d
    return eff


def fetch_table_coords(D: int, N: int, force: bool = False) -> np.ndarray:
    cdir = DATA_DIR / f"d{D}"
    cdir.mkdir(parents=True, exist_ok=True)
    out = cdir / f"code_{D}_{N}.csv"
    if force or not out.exists():
        url = f"https://spherical-codes.org/coordinates/{D}/{N}"
        urllib.request.urlretrieve(url, out)
    from verify import load_csv_code
    return load_csv_code(out)


if __name__ == "__main__":
    eff = load_effective_baselines(force_sync=True)
    print(f"Synced {PLAIN_PATH} ({PLAIN_PATH.stat().st_size} bytes)")
    for n in [300, 400, 500, 600, 700, 752, 812, 900, 972, 1000, 1024]:
        print(f"  D=3, N={n:4d}: effective cos <= {eff[3][n]}")
