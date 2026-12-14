# Two lower energies for the large-$N$ Thomson problem

**OpenPhysics-Bench · Problem 27 · `thomson-large-n`**

The submitted configurations lower the Amore–Wales records by **0.01433508 at $N=532$** and **0.1762174 at $N=2832$**. At $N=972$ the energy matches the Wales–Ulker record within $10^{-4}$. The checker accepted **10/10 instances**: `valid: true`, level **A**, milestone **L3**, score **27.2763**.

## Results

For $N$ unit charges on the unit sphere, the energy is $E=\sum_{i<j}1/\lVert x_i-x_j\rVert_2$. The checker compares its upper bound $E_{\mathrm{hi}}$ with the frozen record $r$ (version `6f700c843a36`, November 3, 2026). Positive gain means lower energy. The table reproduces every instance field from `check_output.txt` and adds the numerical rotational symmetry of each configuration, tested on normalized coordinates with a Euclidean tolerance of $10^{-10}$.

| $N$ | Group | `energy` | `energy_hi` | `err_bound` | `record` | `gain_vs_record` | `status` | `score` | `min_dist` |
|---:|:---:|---:|---:|---:|---:|---:|:---:|---:|---:|
| 532 | D2 | 134735.0572104033 | 134735.0572104035 | 1.962e-10 | 134735.07154548 | 1.433508e-02 | beat | 83.8561 | 0.148827 |
| 743 | C1 | 264837.8978371267 | 264837.8978371271 | 3.901e-10 | 264837.45380335 | -4.440338e-01 | below | 6.8567 | 0.125357 |
| 752 | D3 | 271361.0660081712 | 271361.0660081716 | 3.999e-10 | 271360.98891959 | -7.708858e-02 | below | 11.7019 | 0.125110 |
| 812 | C3 | 316890.5742453848 | 316890.5742453852 | 4.682e-10 | 316890.4580541 | -1.161913e-01 | below | 10.8515 | 0.120474 |
| 912 | D3 | 400657.6588541795 | 400657.6588541801 | 5.943e-10 | 400657.6165027 | -4.235148e-02 | below | 13.9243 | 0.113257 |
| 972 | T | 455651.0809350914 | 455651.0809350921 | 6.774e-10 | 455651.08093509 | -2.039722e-09 | match | 30.0 | 0.110263 |
| 1382 | D3 | 926576.4367271205 | 926576.4367271219 | 1.394e-09 | 926576.09685898 | -3.398681e-01 | below | 9.8871 | 0.092146 |
| 2000 | T | 1950576.1814041492 | 1950576.1814041522 | 2.972e-09 | 1950575.58888456 | -5.925196e-01 | below | 9.7572 | 0.076561 |
| 2832 | T | 3926824.5738503495 | 3926824.5738503556 | 6.053e-09 | 3926824.75006776 | 1.762174e-01 | beat | 84.6193 | 0.064273 |
| 4352 | T | 9311273.7971557956 | 9311273.7971558105 | 1.456e-08 | 9311272.990970789 | -8.061850e-01 | below | 11.3089 | 0.051934 |

## Verification

Run from the package root with Python 3.9 or later. Verification uses only the standard library.

```sh
shasum -a 256 -c SHA256SUMS
python3 -B verify.py
```

`verify.py` reads the 15,289 triples in `submission/thomson.json`, bounds all 18,345,606 pair contributions with integer arithmetic, and reproduces the scores. It also checks that `check_output.txt` and `trace/checker_verdict.json` are byte-identical. [Proof.md](Proof.md) derives the bounds; [log.md](log.md) gives the search parameters and orbit counts.

## References

1. P. Amore and D. J. Wales, “Efficient searches for low-energy structures in clusters with thousands of particles: Application to the Thomson problem,” *J. Chem. Phys.* **165**, 164104 (2026). DOI: `10.1063/5.0355867`; `arXiv:2610.08122`.
2. D. J. Wales and S. Ulker, “Structure and dynamics of spherical crystals characterized for the Thomson problem,” *Phys. Rev. B* **74**, 212101 (2006). DOI: `10.1103/PhysRevB.74.212101`.
3. D. J. Wales, H. McKay, and E. L. Altschuler, “Defect motifs for spherical topologies,” *Phys. Rev. B* **79**, 224115 (2009). DOI: `10.1103/PhysRevB.79.224115`.

## Search environment notes

Certificate verification via `verify.py` uses only the Python 3 standard library and requires no native build or third-party packages. The stochastic search scripts (`search.py`, `explore.py`, `sweep.py`) require NumPy and SciPy together with `relax.cpp` compiled as an ARM64/NEON shared library at `scratch/lib.dylib` (e.g., `clang++ -O3 -shared -fPIC relax.cpp -o scratch/lib.dylib`).
