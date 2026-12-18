# Kerr–de Sitter gravitational real-mode exclusion

**PC-3934 · A partial result for separated gravitational waves**

On an explicit open set of subextremal Kerr–de Sitter metrics, a two-sided current excludes the entire strict real superradiant band left by Casals–Teixeira da Costa. The result is relative to their Proposition 3.8 and covers both spins $s=\pm2$, every integer $m$ and every angular level $\ell\ge\max(2,|m|)$. The residual band is empty for $m=0$.

With event radius one, the set contains the metric with roots $(-2.4,0.2,1,1.2)$ and $a/M\simeq0.847183256742$. The region is specified by four strict inequalities, not by a rotation cutoff.

[Proof and references](PROOF.md) · [Verifier](certify_pc3934.py) · [Preparation record](AI_TRAJECTORY.md)

This is not a solution of unconditional nonlinear stability. The argument does not exclude growing modes, classify stationary perturbations or reconstruct Einstein solutions. Relative to the recent preprint by J. S. Padhi (*Gravitational mode stability and the nonlinear stability of Kerr–de Sitter black holes in the full subextremal range*, Zenodo, `doi:10.5281/zenodo.24146363`, 11 November 2026), which announces full-range spin-$\pm 2$ mode stability using a partially computer-assisted argument, this repository provides a self-contained, elementary, non-computer-assisted two-sided current exclusion of the residual strict real superradiant band on an explicit finite-spin open region together with a direct physical-to-Heun radial/angular bridge.

## Reproduce

Run from the repository root with Python 3 and SymPy, NumPy and SciPy installed. Tested versions are 1.14.0, 2.5.5 and 1.18.1 respectively. No network access or local data files are needed.

```sh
python certify_pc3934.py
shasum -a 256 -c SHA256SUMS.txt
```

**Exact checks.** Symbolic identities cover the physical equation gauges, angular conventions, Heun accessory and permutation, spin-one and spin-two radial intertwiners, current divergence and square completions. Rational inequalities check the all-index estimates and the example. The verifier does not prove the imported spectral equivalence or replace the boundary analysis.

**Numerical checks.** For both spins and $m=-5,\ldots,5$, the script samples 17 equally spaced frequency ratios including the band edges, with zero frequency as an axisymmetric control. It compares lowest Jacobi–Ritz values at orders 16 and 24 using Gauss–Jacobi quadrature, and also evaluates the single-cross-term comparison operator. For nonzero $m$ it uses the 15 interior ratios and 2,001 radial nodes including the endpoints.

| Physical sample minimum | Observed | Required |
|---|---:|---:|
| Lowest angular Ritz value | 0.90854909 | 0.9085 |
| Regular potential $V$ | 5.749346984 | 5.7493 |
| Kinetic coefficient | 0.001809229 | 0.001809 |
| Bulk Schur complement | 0.163273962 | 0.16327 |
| Endpoint $fV-1/6$ | 4.041625719 | 4.04 |

These are finite-sample regression tests, **not** rigorous spectral lower bounds. The all-level argument uses the angular quadratic form, not numerical eigenvalues.
