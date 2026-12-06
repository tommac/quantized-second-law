# Quantized entropy production and a sharp coherent-to-transposition phase transition under reversible microscopic bijections

**Tom Maciejewski** · Preprint, 2026 · [Read the paper (PDF)](paper.pdf) · [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24907019.svg)](https://doi.org/10.5281/zenodo.24907019)

## Abstract

In continuous doubly-stochastic Markov and unitary models of coarse-grained thermodynamics, positive entropy production can be arbitrarily small ($\inf_{\Delta S>0}\Delta S=0$). In an exact finite isolated classical system $\Omega=\bigsqcup_{i=1}^m\Omega_i$ of $N=\sum_{i=1}^m V_i$ microstates evolving under an invertible deterministic bijection $\pi\in\operatorname{Sym}(\Omega)$—a discrete Liouville dynamics that strictly preserves fine-grained Gibbs–Shannon entropy—microstate indivisibility forces the intersection counts $n_{ij}=|\pi(\Omega_j)\cap\Omega_i|$ to be nonnegative integers. Without invoking molecular chaos or external reservoirs, we prove four exact results for Boltzmann–observational macrostate entropy $S_{\mathrm{obs}}(p)=k_B\sum_i p_i\ln(V_i/p_i)$: (1) an exact Bayesian retrodictive Kullback–Leibler decomposition together with the bijection multiplicity formula $\mathcal{N}(n)=(\prod_i (V_i!)^2)/\prod_{i,j} n_{ij}!$ and the wreath-product characterization of universally reversible dynamics; (2) a universal Landauer-type quantum $\Delta S_{\mathrm{obs}}(\pi;e_a)\ge (k_B\ln 2)/V_a$ for every nonzero transition out of any macrostate $\Omega_a$, achieved if and only if $\pi(\Omega_a)$ fills whole macrostates of sum $V_a-1$ plus one microstate in a binary cell ($V_{i_*}=2$); (3) for every minimal-volume macrostate ($2\le V_a=\min_i V_i$), the exact minimum positive jump $k_B\min\{\ln(V_+/V_a),\,V_a^{-1}[(V_a-1)\ln(V_a/(V_a-1))+\ln V_{\min,\ne a}]\}$, revealing a transition at $V_{\min}^*(V_a)=\frac{V_a^2}{V_a-1}V_a^{1/(V_a-1)}=V_a+\ln V_a+1+o(1)$ from coherent wholesale injection to single-microstate transposition; and (4) by coprimality $\gcd(V_a,V_a-1)=1$, uniqueness of $(V_a,V_{\min})=(2,8)$ as the sole integer coexistence point in $\mathbb{Z}_{\ge 2}\times\mathbb{Z}_{>V_a}$.

## What was done

- Exact finite-microstate Liouville identities (Theorem 1): for any partition Omega = bigsqcup_{i=1}^m Omega_i of N = sum V_i microstates and any bijection pi in Sym(Omega), proves the integer transportation multiplicity N(n) = (prod (V_i!)^2) / prod n_{ij}!, the Bayesian retrodictive Kullback-Leibler decomposition of Delta S_obs, and the wreath-product characterization of universally reversible bijections.
- Universal Landauer-type entropy quantum (Theorem 2): every nonzero transition out of macrostate Omega_a produces Delta S_obs(pi; e_a) >= (k_B ln 2)/V_a, with equality if and only if pi(Omega_a) fills whole cells of sum V_a - 1 plus a single microstate inside a binary cell V_{i_*} = 2.
- Sharp phase transition for minimal-volume cells 2 <= V_a = min_i V_i (Theorem 3): exact minimum positive entropy jump k_B min{ln(V_+/V_a), V_a^(-1)[(V_a - 1) ln(V_a/(V_a - 1)) + ln V_{min, != a}]}, crossing over at V_min*(V_a) = (V_a^2/(V_a - 1)) V_a^(1/(V_a - 1)) = V_a + ln V_a + 1 + o(1), with coprimality gcd(V_a, V_a - 1) = 1 proving (V_a, V_min) = (2, 8) is the unique integer coexistence point.

## Contents

| File | What it is |
|---|---|
| [`paper.pdf`](paper.pdf) | The paper (9 pages) |
| [`paper.tex`](paper.tex) | Its LaTeX source |
| [`anc/verify.py`](anc/verify.py) | Standalone Python 3 verification suite (standard library only; ~2 seconds) checking all permutations for N <= 7, all 1,578 partitions and 417,833 integer transition columns for N <= 18, the exact critical-bath series, and coprimality uniqueness up to V_a = 1000. |
| [`anc/verification-output.txt`](anc/verification-output.txt) | What the scripts printed when this version was built |

## Checking the computations

```bash
python3 anc/verify.py
```

## Citing this paper

```bibtex
@misc{maciejewski2026quantizedsecondlaw,
  author = {Maciejewski, Tom},
  title  = {Quantized entropy production and a sharp coherent-to-transposition phase transition under reversible microscopic bijections},
  year   = {2026},
  note   = {Preprint},
  doi    = {10.5281/zenodo.24907019},
}
```

## Status

This is a preprint and has not been peer reviewed. If you find an error, please open an issue.

## License

The paper is licensed under [CC BY 4.0](LICENSE). The code in `anc/` is under the [MIT License](LICENSE-CODE).
