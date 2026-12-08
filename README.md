# Minimum positive one-step observational entropy increase and a coherent-to-transposition crossover under reversible microscopic bijections

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24958484.svg)](https://doi.org/10.5281/zenodo.24958484)

## Abstract

In continuous doubly-stochastic Markov and continuous-angle unitary models of coarse-grained thermodynamics—or under mixed initial macrostate distributions—positive one-step entropy increases can be arbitrarily small ($\inf_{\Delta S>0}\Delta S=0$). For a finite isolated classical system $\Omega=\bigsqcup_{i=1}^m\Omega_i$ of $N=\sum_{i=1}^m V_i$ microstates evolving for one step under an invertible bijection $\pi\in\operatorname{Sym}(\Omega)$ from a uniformly occupied macrostate cell $\Omega_a$ ($p=e_a$), microstate indivisibility forces the overlap counts $n_{ij}=|\pi(\Omega_j)\cap\Omega_i|$ to be nonnegative integers. Building on the classical fixed-margin contingency-table multiplicity $\mathcal{N}(n)=(\prod_i(V_i!)^2)/\prod_{i,j}n_{ij}!$ and the Bayesian retrodictive Kullback–Leibler decomposition of observational entropy $S_{\mathrm{obs}}(p)=k_B\sum_i p_i\ln(V_i/p_i)$ (with wreath-product characterization of universally zero-production bijections), we prove: (1) a universal Landauer-type minimum positive one-step jump $\Delta S_{\mathrm{obs}}(\pi;e_a)\ge(k_B\ln 2)/V_a$, attained if and only if $\pi(\Omega_a)$ fills whole cells of sum $V_a-1$ plus one microstate in a binary cell $V_{i_*}=2$ (realized on $(V_a,V_a-1,2)$ by $4(V_a!)^2$ bijections); (2) for every minimal-volume cell $2\le V_a=\min_i V_i$, the exact minimum positive one-step jump $k_B\min\{\ln(V_+/V_a),\,V_a^{-1}[(V_a-1)\ln(V_a/(V_a-1))+\ln V_{\min,\ne a}]\}$; and (3) under the strict-minimum hypothesis $2\le V_a<V_{\min,\ne a}=V_+=:V_{\min}$, a crossover at $V_{\min}^*(V_a)=\frac{V_a^2}{V_a-1}V_a^{1/(V_a-1)}=V_a+\ln V_a+1+o(1)$ between coherent injection and single-microstate transposition, with $(V_a,V_{\min})=(2,8)$ as the unique strict-regime integer tie (contrasted with tied-minimum $V=(2,2,4)$).

## What was done

- Self-contained finite-bijection preliminaries and zero-production rigidity (Theorem 1): records the fixed-margin contingency-table multiplicity N(n) = (prod (V_i!)^2) / prod n_{ij}!, the Bayesian retrodictive Kullback-Leibler decomposition of one-step observational entropy Delta S_obs, and the wreath-product characterization of bijections reversible across all macrostate distributions.
- Universal Landauer-type minimum positive one-step jump from a uniformly occupied cell (Theorem 2): every positive transition out of macrostate Omega_a satisfies Delta S_obs(pi; e_a) >= (k_B ln 2)/V_a, with equality iff pi(Omega_a) fills whole cells of sum V_a - 1 plus one microstate in a binary cell V_{i_*} = 2 (realized on (V_a, V_a - 1, 2) by N(n) = 4 (V_a!)^2 bijections).
- Exact minimal-cell gap and coherent-to-transposition crossover (Theorem 3): for 2 <= V_a = min_i V_i, proves the exact minimum positive jump k_B min{ln(V_+/V_a), V_a^(-1)[(V_a - 1) ln(V_a/(V_a - 1)) + ln V_{min, != a}]}, crossing over in the strict-minimum regime V_a < V_{min, != a} at V_min*(V_a) = (V_a^2/(V_a - 1)) V_a^(1/(V_a - 1)), with (V_a, V_min) = (2, 8) as the unique strict-regime integer tie (contrasted with tied-minimum V = (2, 2, 4) and gapless mixed preparations).

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (11 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; RuntimeError guards) checking all permutations for N <= 7 (plus V=(3,2,2) -> 144 regression), exact Fraction comparisons across all 1,578 partitions and 417,833 integer transition columns for N <= 18, symbolic Q-series critical-bath expansion, strict vs. tied integer ties, and mixed-state gaplessness. |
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
  doi    = {10.5281/zenodo.24958484},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
