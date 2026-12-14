# Minimum positive one-step observational entropy increase and a coherent-to-transposition crossover under reversible microscopic bijections

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25202511.svg)](https://doi.org/10.5281/zenodo.25202511)

## Abstract

Along continuous one-parameter families of doubly stochastic Markov matrices or unitary rotations connecting the identity to a mixing map—or along mixed initial macrostate families approaching microcanonical equilibrium—strictly positive one-step observational entropy increases can be arbitrarily small ($\inf_{\Delta S>0}\Delta S=0$ across the family). For a finite isolated classical system $\Omega=\bigsqcup_{i=1}^m\Omega_i$ of $N=V_1+\dots+V_m$ microstates evolving for one step under an invertible bijection $\pi\in\operatorname{Sym}(\Omega)$ from a uniformly occupied macrostate cell $\Omega_a$ ($p=e_a$), microstate indivisibility forces the overlap counts $n_{ij}=|\pi(\Omega_j)\cap\Omega_i|$ to be nonnegative integers. Using the fixed-margin overlap-matrix multiplicity $\mathcal{N}(n)=(\prod_i(V_i!)^2)/\prod_{i,j}n_{ij}!$ and the Bayesian retrodictive Kullback–Leibler decomposition of observational entropy $S_{\mathrm{obs}}(p)=k_B\sum_i p_i\ln(V_i/p_i)$ (with wreath-product characterization of universally zero-production bijections), we prove: (1) a sharp universal binary lower bound $\Delta S_{\mathrm{obs}}(\pi;e_a)\ge(k_B\ln 2)/V_a$ on every strictly positive one-step jump, attained if and only if $\pi(\Omega_a)$ fills whole cells of sum $V_a-1$ plus one microstate in a binary cell $V_{i_*}=2$ (where for $V_a\ge 2$ on $(V_a,V_a-1,2)$ one attaining symmetric full overlap matrix has $4(V_a!)^2$ bijection realizations); (2) for every minimal-volume cell $2\le V_a=\min_i V_i$, the exact minimum positive one-step jump $k_B\min\{\ln(V_+/V_a),\,V_a^{-1}[(V_a-1)\ln(V_a/(V_a-1))+\ln V_{\min,\ne a}]\}$; and (3) under the strict-minimum hypothesis $2\le V_a<V_{\min,\ne a}=V_+=:V_{\min}$, a crossover at $V_{\min}^*(V_a)=\frac{V_a^2}{V_a-1}V_a^{1/(V_a-1)}=V_a+\ln V_a+1+o(1)$ between coherent injection and single-microstate transposition, with $(V_a,V_{\min})=(2,8)$ as the unique strict-regime integer tie (contrasted with tied-minimum $V=(2,2,4)$).

## What was done

- Self-contained finite-bijection preliminaries and zero-production rigidity (Theorem 1): records the fixed-margin contingency-table multiplicity N(n) = (prod (V_i!)^2) / prod n_{ij}!, the single-column completion count V_a! (N - V_a)! prod binom(V_i, c_i), the Bayesian retrodictive Kullback-Leibler decomposition of one-step observational entropy Delta S_obs, and the wreath-product characterization of bijections reversible across all macrostate distributions.
- Universal binary lower bound on positive one-step jump from a uniformly occupied cell (Theorem 2): every strictly positive transition out of macrostate Omega_a satisfies Delta S_obs(pi; e_a) >= (k_B ln 2)/V_a, with equality iff pi(Omega_a) fills whole cells of sum V_a - 1 plus one microstate in a binary cell V_{i_*} = 2 (where the displayed symmetric full overlap matrix on (V_a, V_a - 1, 2) for V_a >= 2 has N(n) = 4 (V_a!)^2 realizations).
- Exact minimal-cell gap and coherent-to-transposition crossover (Theorem 3): for 2 <= V_a = min_i V_i, proves the exact minimum positive jump k_B min{ln(V_+/V_a), V_a^(-1)[(V_a - 1) ln(V_a/(V_a - 1)) + ln V_{min, != a}]}, crossing over under the strict-minimum hypothesis V_a < V_{min, != a} at V_min*(V_a) = (V_a^2/(V_a - 1)) V_a^(1/(V_a - 1)), with (V_a, V_min) = (2, 8) as the unique strict-regime integer tie (contrasted with tied-minimum V = (2, 2, 4), the two-cell inverse-repreparation witness V = (2, 2), and gapless mixed preparations).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (12 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking all permutations for N <= 7 (full-matrix 144 vs. single-column 288 realizations on V=(3,2,2), two-cell V=(2,2) inverse-repreparation witness, multi-density retrodictive KL), exact Fraction comparisons across all 1,578 partitions and 417,833 columns for N <= 18 with existence guards, symbolic Q[L] series, strict (2,8) vs. tied V=(2,2,4), and multi-delta 27/16 mixed-state convergence. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026quantizedsecondlaw,
  author = {Maciejewski, Tom},
  title  = {Minimum positive one-step observational entropy increase and a coherent-to-transposition crossover under reversible microscopic bijections},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.25202511},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
