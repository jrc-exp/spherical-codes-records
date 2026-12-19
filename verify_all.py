"""Independently re-verify every record in records/ against the spherical-codes.org table.

For each file listed in certified_audit.json this script
  * parses the file byte for byte as spherical-codes.org/upload-code describes,
  * checks the upload format limits (UTF-8, <= 128 characters per coordinate,
    <= 8 MiB per file, 3 <= D <= 32, 2D < N <= 1024),
  * computes the maximal cosine in exact integer arithmetic, rounded up to 12 decimals,
  * checks it equals the value recorded in certified_audit.json,
  * checks it is strictly below min_{N' >= N} cos_table(D, N'), and
  * recomputes which codes are non-redundant (frontier) under the upload rule
    "larger codes first; a code made redundant by a larger code in the upload is skipped".

Usage:
    python verify_all.py            # against the committed snapshot baselines/plain.txt
    python verify_all.py --live     # download the live table to baselines/plain_live.txt
"""
from __future__ import annotations

import argparse
import json
import sys
from decimal import Decimal
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "scripts"))

from baselines import load_effective_baselines  # noqa: E402
from verify import verify_file  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--live", action="store_true", help="download the live table (snapshot is not overwritten)")
    ap.add_argument("--plain", type=Path, help="use this plain-text table instead of the snapshot")
    args = ap.parse_args()

    eff = load_effective_baselines(force_sync=args.live, plain_path=args.plain)
    manifest = json.loads((ROOT / "certified_audit.json").read_text(encoding="utf-8"))
    recs = manifest["records"]
    errors: list[str] = []

    listed = {rec["file"] for rec in recs}
    on_disk = {p.relative_to(ROOT).as_posix() for p in (ROOT / "records").rglob("*.csv")}
    for f in sorted(on_disk - listed):
        errors.append(f"{f}: on disk but not in certified_audit.json")
    for f in sorted(listed - on_disk):
        errors.append(f"{f}: in certified_audit.json but missing on disk")

    cos12: dict[tuple[int, int], Decimal] = {}
    n_beat = 0
    crlf = 0
    for rec in recs:
        D, N, f = rec["D"], rec["N"], rec["file"]
        if f not in on_disk:
            continue
        r = verify_file(ROOT / f, eff[D][N], D=D, N=N)
        crlf += bool(r.get("crlf"))
        for p in r["format_problems"]:
            errors.append(f"{f}: {p}")
        if r.get("cos_12_up") != rec["our_cos_12_up"]:
            errors.append(f"{f}: cosine {r.get('cos_12_up')} != recorded {rec['our_cos_12_up']}")
        if r.get("strict_beat"):
            n_beat += 1
        else:
            errors.append(f"{f}: {r.get('cos_12_up')} does not beat {eff[D][N]}")
        cos12[(D, N)] = Decimal(r["cos_12_up"])

    frontier_mismatch = 0
    n_frontier = 0
    for rec in recs:
        D, N = rec["D"], rec["N"]
        if (D, N) not in cos12:
            continue
        larger = [c for (d, n), c in cos12.items() if d == D and n > N]
        is_front = cos12[(D, N)] < min(larger, default=Decimal(2))
        n_frontier += is_front
        if is_front != bool(rec["non_redundant"]):
            frontier_mismatch += 1
            errors.append(f"{rec['file']}: non_redundant={rec['non_redundant']} but recomputed {is_front}")

    src = "live" if args.live else (str(args.plain) if args.plain else "snapshot")
    print(f"Exact verification against the {src} table: {n_beat}/{len(recs)} records strictly beat it.")
    print(f"Non-redundant (frontier) codes recomputed: {n_frontier}; mismatches with manifest: {frontier_mismatch}.")
    if crlf:
        print(f"Note: {crlf} files use CRLF line endings (accepted by the site, but LF is preferred).")
    if errors:
        print(f"{len(errors)} problem(s):")
        for e in errors[:50]:
            print("  " + e)
        return 1
    print("All checks passed.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
