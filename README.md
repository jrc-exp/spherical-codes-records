# Spherical codes

**2026-12-20 14:10:15 UTC**

| Dimension | Accepted and listed | Total entries | Share |
|---:|---:|---:|---:|
| **All** | **14,608** | **18,899** | **77.30%** |
| 3 | 450 | 1,018 | 44.20% |
| 4 | 568 | 1,008 | 56.35% |
| 5 | 672 | 983 | 68.36% |
| 6 | 728 | 940 | 77.45% |
| 7 | 519 | 742 | 69.95% |
| 8 | 635 | 883 | 71.91% |
| 9 | 513 | 671 | 76.45% |
| 10 | 363 | 561 | 64.71% |
| 11 | 538 | 710 | 75.77% |
| 12 | 627 | 756 | 82.94% |
| 13 | 537 | 661 | 81.24% |
| 14 | 518 | 640 | 80.94% |
| 15 | 316 | 455 | 69.45% |
| 16 | 403 | 506 | 79.64% |
| 17 | 350 | 448 | 78.13% |
| 18 | 408 | 517 | 78.92% |
| 19 | 383 | 474 | 80.80% |
| 20 | 177 | 285 | 62.11% |
| 21 | 49 | 137 | 35.77% |
| 22 | 88 | 185 | 47.57% |
| 23 | 219 | 309 | 70.87% |
| 24 | 408 | 515 | 79.22% |
| 25 | 619 | 688 | 89.97% |
| 26 | 718 | 775 | 92.65% |
| 27 | 716 | 758 | 94.46% |
| 28 | 641 | 682 | 93.99% |
| 29 | 618 | 661 | 93.49% |
| 30 | 587 | 626 | 93.77% |
| 31 | 557 | 591 | 94.25% |
| 32 | 683 | 712 | 95.93% |
| 52 | 0 | 1 | 0.00% |
| 64 | 0 | 1 | 0.00% |

Each count includes only [table entries](https://spherical-codes.org/) credited to Joseph Ryan Crawford that match an accepted submission by dimension, point count, and score. Each size counts once.

## Algebraic search

We minimized the largest cosine between distinct points, using symmetry to reduce the number of variables and then relaxing it to improve the spacing.

- **Group orbits.** We optimized one representative per orbit, then [relaxed the symmetry](scripts/hunt_v5_round2.py). Passing from the dihedral group $D_3$ to its cyclic subgroup $C_3$ splits a generic orbit of six points into two independently movable triples.
- **Hopf fibers.** We placed points at equal phase intervals on [Hopf circles](https://arxiv.org/abs/2008.10728). When neighboring points on a circle limited the spacing, we [twisted them off the circle](scripts/final_polish.py) in an orthogonal direction. A suitable twist lowers their cosine at second order, even when its first derivative vanishes.
- **Binary symplectic geometry.** We recovered a $(16,6,2)$ block design from Ericson and Zinoviev’s configuration in the [table archive](https://hdl.handle.net/1721.1/153543). Its parity constraints gave us 2,016 additional directions in 63 orthonormal bases with both signs. [Six-bit labels](scripts/symplectic_frames.py) tell us which bases can sit close together. We alternated this discrete choice with continuous optimization of the layers.
- **Finite geometry.** In a separate experiment, we used lines of the [projective plane over four elements](https://arxiv.org/abs/math/0607448) to choose signed vectors. We ordered their motions so each tangent step only had to avoid increasing inner products with later contacts to first order. Smaller subsequent moves preserved the gaps already opened.

<details>
<summary>How the six-bit reduction works</summary>

A layer sends every unit vector $u$ in a signed basis to $(a_i u,b_i)$ with $a_i>0$ and $a_i^2+\lVert b_i\rVert^2=1$. The largest cosine between two layers is

$$
b_i\cdot b_j+a_i a_j c_{ij}.
$$

For distinct full bases, the maximum dot product $c_{ij}$ between their signed vectors is either $1/4$ or $1/2$. Join the pairs with value $1/4$. Their adjacency matrix has rank six over $\mathbb F_2$. Six independent columns label the bases by all 63 nonzero six-bit words. The generator checks that adjacency is a nondegenerate alternating bilinear form on these labels, giving the [symplectic graph](https://link.springer.com/article/10.1007/s10623-015-0127-x).

If $1/2$ would put a pair above the target but $1/4$ fits, the labels must be adjacent. We search for compatible assignments, skip choices related by symmetries fixing the labels already assigned, and check every pair after expanding the code.

Run `python scripts/symplectic_frames.py layers.csv` with NumPy to try an icosahedral layout. The example needs no compiler or downloads.

</details>

We also used random starts, point deletion, and refinement of published configurations from the [Table of spherical codes](https://hdl.handle.net/1721.1/153543) and [contributor archives](https://doi.org/10.5281/zenodo.25018944). Exact arithmetic verifies the scores of the resulting coordinates. These bounds do not establish optimality.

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
