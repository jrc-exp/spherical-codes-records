"""Standalone 55-digit Decimal verifier for all certified records in records/."""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "scripts"))

from baselines import load_effective_baselines
from verify import check_against_baseline, load_csv_code


def main():
    ap = argparse.ArgumentParser(description="Independently verify all spherical code records to 55-digit Decimal.")
    ap.add_argument("--live", action="store_true", help="Re-download live spherical-codes.org/plain before verifying")
    args = ap.parse_args()

    # Point baselines module to repo's baselines/plain.txt
    import baselines as bm
    bm.DATA_DIR = ROOT / "baselines"
    bm.PLAIN_PATH = ROOT / "baselines" / "plain.txt"

    eff = load_effective_baselines(force_sync=args.live)
    manifest = json.loads((ROOT / "certified_audit.json").read_text(encoding="utf-8"))
    recs = manifest["records"]

    passed = 0
    failed = []
    for rec in recs:
        D, N = rec["D"], rec["N"]
        X = load_csv_code(ROOT / rec["file"])
        assert X.shape == (N, D), f"Shape mismatch for {rec['file']}: {X.shape}"
        r = check_against_baseline(X, eff[D][N])
        if r["strict_beat"]:
            passed += 1
        else:
            failed.append((D, N, r["cos_12_up"], eff[D][N]))

    print(f"55-Digit Decimal Verification: {passed}/{len(recs)} strictly beat {'live' if args.live else 'snapshot'} spherical-codes.org table.")
    if failed:
        print(f"Non-beats ({len(failed)}):")
        for item in failed[:20]:
            print(" ", item)
        sys.exit(1)


if __name__ == "__main__":
    main()
