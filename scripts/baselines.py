"""Table baselines from spherical-codes.org/plain.

The committed snapshot ``baselines/plain.txt`` (repository root) is never overwritten.
``sync_plain()`` downloads the live table to ``baselines/plain_live.txt`` instead.
"""
from __future__ import annotations

import urllib.request
from decimal import Decimal
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
DATA_DIR = REPO / "baselines"
PLAIN_PATH = DATA_DIR / "plain.txt"            # committed snapshot (read only)
LIVE_PATH = DATA_DIR / "plain_live.txt"        # written by sync_plain()
CACHE_DIR = DATA_DIR / "cache"                 # downloaded table coordinates
USER_AGENT = "spherical-codes-records verifier (+https://github.com/jrc-exp/spherical-codes-records)"


def _download(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=60) as r:
        data = r.read()
    tmp = dest.with_suffix(dest.suffix + ".part")
    tmp.write_bytes(data)
    tmp.replace(dest)
    return dest


def sync_plain(force: bool = True) -> Path:
    """Download the live table to baselines/plain_live.txt and return its path."""
    if force or not LIVE_PATH.exists():
        _download("https://spherical-codes.org/plain", LIVE_PATH)
    return LIVE_PATH


def load_table(plain_path: str | Path | None = None) -> dict[int, dict[int, str]]:
    """Raw table: cos[D][N] as the exact decimal string printed by the site."""
    path = Path(plain_path) if plain_path else PLAIN_PATH
    raw: dict[int, dict[int, str]] = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            parts = line.strip().split(",")
            if len(parts) < 3:
                continue
            raw.setdefault(int(parts[0]), {})[int(parts[1])] = parts[2].strip()
    return raw


def load_effective_baselines(force_sync: bool = False,
                             plain_path: str | Path | None = None) -> dict[int, dict[int, str]]:
    """effective[D][N] = min_{N' >= N} cos_table(D, N'), as an exact decimal string.

    This is spherical-codes.org's acceptance rule: a code at (D, N) is added iff its
    cosine rounded up to twelve decimals is strictly smaller than effective[D][N]
    ("including values derived from other entries").  force_sync=True downloads the live
    table to baselines/plain_live.txt and uses it; the snapshot is left untouched.
    """
    if force_sync:
        plain_path = sync_plain(force=True)
    raw = load_table(plain_path)
    eff: dict[int, dict[int, str]] = {}
    for d, mp in raw.items():
        if not (3 <= d <= 32):
            continue
        best_dec, best_str = Decimal("2"), "2.000000000000"
        eff_d: dict[int, str] = {}
        for n in range(max(mp), 2 * d, -1):
            if n in mp and Decimal(mp[n]) < best_dec:
                best_dec, best_str = Decimal(mp[n]), mp[n]
            eff_d[n] = best_str
        eff[d] = eff_d
    return eff


def fetch_table_coords(D: int, N: int, force: bool = False) -> np.ndarray:
    out = CACHE_DIR / f"d{D}" / f"code_{D}_{N}.csv"
    if force or not out.exists():
        _download(f"https://spherical-codes.org/coordinates/{D}/{N}", out)
    from verify import load_csv_code
    return load_csv_code(out)


if __name__ == "__main__":
    eff = load_effective_baselines(force_sync=True)
    print(f"Synced {LIVE_PATH} ({LIVE_PATH.stat().st_size} bytes)")
    for n in [300, 400, 500, 600, 700, 752, 812, 900, 972, 1000, 1024]:
        print(f"  D=3, N={n:4d}: effective cos <= {eff[3][n]}")
