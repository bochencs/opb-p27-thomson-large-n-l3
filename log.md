# Search log

## From icosahedral to tetrahedral orbits

The first icosahedral searches stalled above the frozen records. Switching from 60 rotations to the 12 proper rotations of a tetrahedron allowed more sites to move independently. At $N=2832$, 236 representatives generated the entire configuration. Seed 125 reached the improved energy at restart 4, move 18. The same construction with 81 representatives matched the $N=972$ record.

## Dihedral search

At $N=532$, the winning D2 configuration used 132 four-point orbits and two antipodal pairs on rotation axes. Varying the occupied axes selected option 3. Seed 130 reached the improved energy at restart 3, move 11.

`search.py` constructs the rotation groups and expands each representative into its orbit. `sweep.py` alternates random restarts with local displacements or relocation to the center of a large empty spherical cap identified from the convex hull. `relax.cpp` renormalizes the representatives and uses tangent gradients with a ten-step L-BFGS history. `explore.py` retains up to twelve minima and targets sites whose hull degree differs from six.

## Selected runs

Before serialization and any unrestricted refinement, each symmetry construction satisfies $N=m|G|+f$, with $m$ full orbits and $f$ sites on rotation axes. Indices start at zero. For `sweep.py`, the last column gives restart and move; for the other drivers it gives the iteration.

| $N$ | Group | $m$ | $f$ | Driver | Seed | Axis option | Best step |
|---:|:---:|---:|---:|:---|---:|---:|:---|
| 532 | D2 | 132 | 4 | `sweep.py` | 130 | 3 | 3, 11 |
| 743 | C1 | 743 | 0 | `explore.py` | 136 | 0 | 144 |
| 752 | D3 | 124 | 8 | `sweep.py` | 130 | 1 | 4, 5 |
| 812 | C3 | 270 | 2 | `sweep.py` | 131 | 0 | 184, 32 |
| 912 | D3 | 152 | 0 | `sweep.py` | 128 | 0 | 124, 11 |
| 972 | T | 81 | 0 | `sweep.py` | 127 | 0 | 25, 5 |
| 1382 | D3 | 229 | 8 | `sweep.py` | 130 | 1 | 18, 13 |
| 2000 | T | 166 | 8 | `search.py` | 24 | 0 | 394 |
| 2832 | T | 236 | 0 | `sweep.py` | 125 | 0 | 4, 18 |
| 4352 | T | 362 | 8 | `sweep.py` | 129 | 0 | 155, 12 |

The D3 configurations at $N=752,912,1382$ also underwent unrestricted refinement with `explore.py` (C1, seed 136). In each case the selected output came from iteration 0 and retained the D3 structure. Re-expanding the submitted representatives using the $D_3$ group and the selected axis sites reproduces the submitted coordinates with maximum pointwise Euclidean discrepancy below $6\times10^{-16}$.

The final checker run evaluated all ten expanded configurations in `submission/thomson.json` and returned **A · L3 · 27.2763**. `check_output.txt` and `trace/checker_verdict.json` preserve that verdict.
