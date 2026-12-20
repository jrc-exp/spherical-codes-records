# Spherical codes

**2026-12-20 12:57:15 UTC**

| Dimension | Accepted and listed | Total entries | Share |
|---:|---:|---:|---:|
| **All** | **14,535** | **18,824** | **77.22%** |
| 3 | 450 | 1,018 | 44.20% |
| 4 | 567 | 1,007 | 56.31% |
| 5 | 670 | 981 | 68.30% |
| 6 | 724 | 936 | 77.35% |
| 7 | 517 | 740 | 69.86% |
| 8 | 634 | 882 | 71.88% |
| 9 | 512 | 670 | 76.42% |
| 10 | 357 | 555 | 64.32% |
| 11 | 539 | 711 | 75.81% |
| 12 | 622 | 751 | 82.82% |
| 13 | 535 | 658 | 81.31% |
| 14 | 511 | 633 | 80.73% |
| 15 | 308 | 448 | 68.75% |
| 16 | 403 | 506 | 79.64% |
| 17 | 350 | 448 | 78.13% |
| 18 | 408 | 517 | 78.92% |
| 19 | 378 | 469 | 80.60% |
| 20 | 175 | 283 | 61.84% |
| 21 | 49 | 137 | 35.77% |
| 22 | 85 | 182 | 46.70% |
| 23 | 219 | 309 | 70.87% |
| 24 | 404 | 511 | 79.06% |
| 25 | 611 | 680 | 89.85% |
| 26 | 713 | 770 | 92.60% |
| 27 | 702 | 744 | 94.35% |
| 28 | 654 | 694 | 94.24% |
| 29 | 629 | 672 | 93.60% |
| 30 | 586 | 624 | 93.91% |
| 31 | 548 | 582 | 94.16% |
| 32 | 675 | 704 | 95.88% |
| 52 | 0 | 1 | 0.00% |
| 64 | 0 | 1 | 0.00% |

Each count includes only [table entries](https://spherical-codes.org/) credited to Joseph Ryan Crawford that match an accepted submission by dimension, point count, and score. Each size counts once.

We used symmetric constructions, random starts, and point deletion. We also refined published configurations from the [Table of spherical codes](https://hdl.handle.net/1721.1/153543) and [contributor archives](https://doi.org/10.5281/zenodo.25018944). The solvers minimize the largest pairwise cosine. Exact arithmetic verifies each reported score. These are numerical bounds.

[Generate candidates](scripts/generate_codes.py) · [Refine a code](scripts/polish_codes.py) · [Verify scores](scripts/verify.py) · [Original December 18 audit](https://github.com/jrc-exp/spherical-codes-records/blob/fecd116ebaa93f5999628443770a42bb43602ed5/README.md)

<details>
<summary>Run the offline examples</summary>

Use Python 3.10+, NumPy, and a C++17 compiler. Build the three CPU libraries from the repository root.

**Linux**

```bash
mkdir -p scripts/build/methods
for name in pressure multipliers inertia
do
  g++ -std=c++17 -O3 -DNDEBUG -fPIC -ffp-contract=fast -shared "src/$name.cpp" -o "scripts/build/methods/$name.so"
done
```

**Windows with PowerShell and MinGW-w64**

```powershell
New-Item -ItemType Directory -Force scripts/build/methods | Out-Null
foreach ($name in 'pressure', 'multipliers', 'inertia') {
  g++ -std=c++17 -O3 -DNDEBUG -ffp-contract=fast -static -static-libgcc -static-libstdc++ -shared "src/$name.cpp" -o "scripts/build/methods/$name.dll"
}
```

**Generate and refine**

```sh
python scripts/test_methods.py
python scripts/generate_codes.py --dimension 3 --points 12 --starts 4 seed.csv
python scripts/polish_codes.py seed.csv refined.csv --thorough --workers 3
```

For point deletion, replace `--dimension 3` with `--parent larger.csv`. The generator also supports `--backend cuda` with NVRTC or `--backend opencl` with PyOpenCL and a GPU supporting double precision and 256-thread work groups.

Both commands write a new CSV and report the maximum cosine rounded up to 12 decimal places. Refinement runs three CPU checks on the same coordinates and repeats them after any strict improvement. The [original data](records/) can be checked against the December 18 baseline with `python verify_all.py`.

</details>
