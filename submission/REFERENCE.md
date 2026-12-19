# Upload notes (nothing has been uploaded)

Upload form: https://spherical-codes.org/upload-code

1. Re-check against the live table: `python verify_all.py --live`
2. Rebuild the package if anything changed: `python scripts/package_submission.py`
3. Upload `submission/frontier_codes.zip` (one archive; the site accepts .zip, up to 10,000 files and 256 MiB).

Suggested text for the "Reference or name" field (at most 2000 characters):

    Joseph Ryan Crawford, 2026.

If the repository is made public or archived (for example on Zenodo), add its link or DOI, e.g.
`Joseph Ryan Crawford, 2026, https://github.com/jrc-exp/spherical-codes-records.`
The site asks for an email address separately; it is not shown publicly.

`manifest.csv` lists each code's cosine (rounded up to 12 decimals) and the table value it beat
in the 2026-12-18 snapshot.
