# Spherical codes

| Snapshot (UTC) | Accepted and listed | Total table entries | Share |
|---|---:|---:|---:|
| 2026-12-20 12:57:15 | **14,535** | 18,824 | **77.22%** |

We counted each entry credited to Joseph Ryan Crawford in [Henry Cohn’s table](https://spherical-codes.org/) once if its dimension, point count, and score matched an accepted submission.

We used symmetric constructions, random starts, and point deletion. We also refined published configurations from the [Table of spherical codes](https://hdl.handle.net/1721.1/153543) and [contributor archives](https://doi.org/10.5281/zenodo.25018944). The solvers minimize the largest pairwise cosine. Exact arithmetic verifies each reported score. Global optimality remains a separate question.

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
