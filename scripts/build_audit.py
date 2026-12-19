"""Rebuild certified_audit.json and RESULTS.md from the files in records/.

Everything numeric is recomputed here with the exact verifier (scripts/verify.py) against
the committed table snapshot baselines/plain.txt.  Two hand-maintained inputs supply what
cannot be computed:
  * records/provenance.json      method tag of each frontier code, keyed "D,N"
  * baselines/table_refs.json    the table's reference text for each row that sets a
                                 baseline here, keyed "D,N" (copied verbatim from
                                 spherical-codes.org on the snapshot date)

Usage:  python scripts/build_audit.py [--repo PATH] [--out PATH]
"""
from __future__ import annotations

import argparse
import hashlib
import json
import sys
from collections import Counter
from decimal import Decimal
from pathlib import Path


HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from baselines import load_effective_baselines, load_table  # noqa: E402
from verify import read_code_tokens, verify_file  # noqa: E402

SNAPSHOT_DATE = "2026-12-18"


def holder_name(ref: str) -> str:
    return ref.split(",")[0].strip()


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--repo", type=Path, default=HERE.parent)
    ap.add_argument("--out", type=Path, default=None)
    args = ap.parse_args()
    repo, out = args.repo, (args.out or args.repo)

    plain = repo / "baselines" / "plain.txt"
    table = load_table(plain)
    eff = load_effective_baselines(plain_path=plain)
    prov = json.loads((repo / "records" / "provenance.json").read_text(encoding="utf-8"))
    refs = json.loads((repo / "baselines" / "table_refs.json").read_text(encoding="utf-8"))

    recs = []
    for p in sorted((repo / "records").rglob("code_*_*.csv"), key=lambda q: tuple(map(int, q.stem.split("_")[1:3]))):
        D, N = map(int, p.stem.split("_")[1:3])
        r = verify_file(p, eff[D][N], D=D, N=N)
        if r["format_problems"] or not r["strict_beat"]:
            raise SystemExit(f"{p}: does not verify: {r['format_problems']} {r.get('cos_12_up')} vs {eff[D][N]}")
        base_n = min((n for n in table[D] if n >= N and table[D][n] == eff[D][N]))
        recs.append({
            "D": D, "N": N, "file": p.relative_to(repo).as_posix(),
            "baseline_cos": eff[D][N], "baseline_row_N": base_n,
            "table_has_row": N in table[D],
            "our_cos_12_up": r["cos_12_up"], "cos_exact": r["cos_exact"],
            "gain_exact": r["gain_exact"], "tight_contacts_1e9": r["tight_contacts_1e9"],
            "eta_d3": r["eta_d3"],
            "prev_holder": refs[f"{D},{base_n}"],
        })

    # frontier = not dominated (12-decimal values) by any larger code in records/
    for rec in recs:
        larger = [Decimal(q["our_cos_12_up"]) for q in recs if q["D"] == rec["D"] and q["N"] > rec["N"]]
        rec["non_redundant"] = Decimal(rec["our_cos_12_up"]) < min(larger, default=Decimal(2))
    front = {(q["D"], q["N"]): q for q in recs if q["non_redundant"]}
    for rec in recs:
        key = f"{rec['D']},{rec['N']}"
        larger_front = [n for (d, n) in front if d == rec["D"] and n > rec["N"]]
        rec["method"] = prov.get(key, {}).get("method", "dominated")
        if larger_front:
            parent = min(larger_front)
            child = {tuple(t) for t in read_code_tokens(repo / rec["file"])[0]}
            par = {tuple(t) for t in read_code_tokens(repo / front[(rec["D"], parent)]["file"])[0]}
            if child <= par:
                rec["method"] = f"delete_{parent - rec['N']}_from_N{parent}"
                rec["parent_N"] = parent

    by_dim = {}
    for D in sorted({q["D"] for q in recs}):
        qs = [q for q in recs if q["D"] == D]
        by_dim[str(D)] = {"codes": len(qs), "non_redundant_codes": sum(q["non_redundant"] for q in qs),
                          "existing_table_rows_lowered": sum(q["table_has_row"] for q in qs)}
    n_rows = sum(len(table[d]) for d in table if 3 <= d <= 32)
    manifest = {
        "audit_date": SNAPSHOT_DATE,
        "table_snapshot": "baselines/plain.txt",
        "table_snapshot_sha256": hashlib.sha256(plain.read_bytes()).hexdigest(),
        "table_snapshot_rows_d3_to_d32": n_rows,
        "codes_in_records": len(recs),
        "strictly_non_redundant_codes": sum(q["non_redundant"] for q in recs),
        "cascade_codes": sum(not q["non_redundant"] for q in recs),
        "existing_table_rows_lowered": sum(q["table_has_row"] for q in recs),
        "by_dimension": by_dim,
        "by_previous_holder_all": dict(Counter(holder_name(q["prev_holder"]) for q in recs).most_common()),
        "by_previous_holder_non_redundant": dict(Counter(holder_name(q["prev_holder"]) for q in recs if q["non_redundant"]).most_common()),
        "notes": [
            "baseline_cos is min over N' >= N of the table value (the site's acceptance rule).",
            "Rows with table_has_row = false are values of N the table omits because a larger N dominates them; "
            "prev_holder is then the reference of row baseline_row_N.",
            "Cascade codes (non_redundant = false) are redundant for upload: the site skips a code that a larger "
            "code in the same upload makes redundant.",
        ],
        "records": recs,
    }
    (out).mkdir(parents=True, exist_ok=True)
    with open(out / "certified_audit.json", "w", encoding="utf-8", newline="\n") as f:
        json.dump(manifest, f, indent=2, ensure_ascii=False)
        f.write("\n")

    L = []
    L.append(f"# Certified spherical-code records ({manifest['strictly_non_redundant_codes']} non-redundant codes; "
             f"{len(recs)} values of (D, N) lowered)\n")
    L.append("Every file in `records/` is read byte for byte and its maximal cosine is decided in exact integer "
             "arithmetic, rounded up to twelve decimals (`scripts/verify.py`). Each value is strictly below the "
             f"effective table value min over N' >= N of cos(D, N') in the spherical-codes.org snapshot of {SNAPSHOT_DATE} "
             "(`baselines/plain.txt`). Regenerate this file with `python scripts/build_audit.py`.\n")
    L.append(f"- **Frontier = Yes ({manifest['strictly_non_redundant_codes']}):** not dominated by any larger code here. These are the codes to upload.")
    L.append(f"- **Frontier = No ({manifest['cascade_codes']}):** obtained by deleting points from the next larger frontier code; "
             "they lower the table's value for that N but are redundant for upload.")
    L.append("- **Row = No:** the table has no row for this N because a larger N already dominates it; the baseline and previous holder come from row N'.\n")
    L.append("| D | N | Frontier | Row | Baseline (N') | Ours (12-dec ceiling) | Exact gain | Contacts (1e-9) | Method | File | Previous holder (table reference, verbatim) |")
    L.append("|---:|---:|:---:|:---:|---:|---:|---:|---:|---|---|---|")
    for q in recs:
        bn = "" if q["baseline_row_N"] == q["N"] else f" ({q['baseline_row_N']})"
        L.append(f"| {q['D']} | {q['N']} | {'Yes' if q['non_redundant'] else 'No'} | {'Yes' if q['table_has_row'] else 'No'} | "
                 f"`{q['baseline_cos']}`{bn} | `{q['our_cos_12_up']}` | `+{q['gain_exact']:.3e}` | {q['tight_contacts_1e9']} | "
                 f"`{q['method']}` | [{Path(q['file']).name}]({q['file']}) | {q['prev_holder'].replace('|', chr(92) + '|')} |")
    with open(out / "RESULTS.md", "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(L) + "\n")
    print(f"{len(recs)} records, {manifest['strictly_non_redundant_codes']} non-redundant, "
          f"{manifest['existing_table_rows_lowered']} existing table rows lowered")
    return 0


if __name__ == "__main__":
    sys.exit(main())
