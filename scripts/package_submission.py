"""Package the non-redundant codes for https://spherical-codes.org/upload-code.

Writes submission/frontier_codes.zip with one file per code, named code_D_N.txt, holding the
exact bytes of records/dD/code_D_N.csv (UTF-8, LF, one point per line).  Only codes with
non_redundant = true in certified_audit.json are included: the site processes larger codes
first and skips a code that a larger code in the same upload makes redundant.
Nothing is uploaded.  Run verify_all.py --live first.

Usage:  python scripts/package_submission.py [--repo PATH]
"""
from __future__ import annotations

import argparse
import json
import sys
import zipfile
from pathlib import Path

HERE = Path(__file__).resolve().parent


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", type=Path, default=HERE.parent)
    args = ap.parse_args()
    repo = args.repo
    recs = json.loads((repo / "certified_audit.json").read_text(encoding="utf-8"))["records"]
    front = [r for r in recs if r["non_redundant"]]
    out = repo / "submission" / "frontier_codes.zip"
    out.parent.mkdir(parents=True, exist_ok=True)
    with zipfile.ZipFile(out, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for r in sorted(front, key=lambda r: (r["D"], -r["N"])):
            data = (repo / r["file"]).read_bytes()
            assert b"\r" not in data and len(data) <= 8 * 1024 * 1024
            info = zipfile.ZipInfo(f"code_{r['D']}_{r['N']}.txt", date_time=(2026, 12, 18, 0, 0, 0))
            info.compress_type = zipfile.ZIP_DEFLATED
            z.writestr(info, data)
    lines = [f"{r['D']},{r['N']},{r['our_cos_12_up']},{r['baseline_cos']}" for r in sorted(front, key=lambda r: (r["D"], r["N"]))]
    (repo / "submission" / "manifest.csv").write_text("D,N,cosine_12_up,table_value_at_snapshot\n" + "\n".join(lines) + "\n",
                                                      encoding="utf-8", newline="\n")
    print(f"{len(front)} codes -> {out} ({out.stat().st_size} bytes)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
