#!/usr/bin/env python3
"""Standalone verification suite for:
Minimum positive one-step observational entropy increase and a coherent-to-transposition
crossover under reversible microscopic bijections.

Uses only the Python 3 standard library (fractions, itertools, math, platform, sys) with
explicit RuntimeError guards (never stripped under python3 -O) so that offline container
replay runs deterministically with zero external dependencies.
"""
from fractions import Fraction
import itertools
import math
import platform
import sys


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise RuntimeError(f"VERIFICATION FAILED: {msg}")


def S_obs(p: list[float], V: list[int]) -> float:
    total = 0.0
    for pi, Vi in zip(p, V):
        if pi > 1e-15:
            total += pi * math.log(Vi / pi)
    return total


def partitions(n: int, min_val: int = 1):
    if n == 0:
        yield []
        return
    for first in range(min_val, n + 1):
        for rest in partitions(n - first, first):
            yield [first] + rest


def enum_columns(V: list[int], target: int):
    m = len(V)

    def rec(idx: int, rem: int):
        if idx == m - 1:
            if 0 <= rem <= V[idx]:
                yield (rem,)
            return
        rem_cap = sum(V[idx + 1 :])
        for take in range(max(0, rem - rem_cap), min(V[idx], rem) + 1):
            for tail in rec(idx + 1, rem - take):
                yield (take,) + tail

    return rec(0, target)


def col_ratio_exact(col: tuple[int, ...], V: list[int]) -> Fraction:
    """Exact rational exponential R(c) = prod_{c_i > 0} (V_i / c_i)^{c_i} = exp(V_a * Delta S_obs / k_B)."""
    num = 1
    den = 1
    for ci, Vi in zip(col, V):
        if ci > 0:
            num *= Vi**ci
            den *= ci**ci
    return Fraction(num, den)


def verify_permutations_and_retrodiction() -> None:
    # Explicit regression test for Theorem 2 witness multiplicity 4 * (V_a!)^2 at V_a = 3, V = (3, 2, 2):
    V_reg = [3, 2, 2]
    target_mat = ((0, 2, 1), (2, 0, 0), (1, 0, 1))
    cell_reg = [0, 0, 0, 1, 1, 2, 2]
    reg_hits = 0
    for perm in itertools.permutations(range(7)):
        mat = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
        for u, pu in enumerate(perm):
            mat[cell_reg[pu]][cell_reg[u]] += 1
        if tuple(tuple(r) for r in mat) == target_mat:
            reg_hits += 1
    require(
        reg_hits == 4 * (math.factorial(3) ** 2) == 144,
        f"Expected 4*(3!)^2 = 144 realizations on V=(3,2,2), got {reg_hits}",
    )

    max_kl_err = 0.0
    for N in range(2, 8):
        perms = list(itertools.permutations(range(N)))
        for V in partitions(N):
            if len(V) < 2:
                continue
            m = len(V)
            cell_of: list[int] = []
            for idx, v in enumerate(V):
                cell_of.extend([idx] * v)

            counts: dict[tuple[tuple[int, ...], ...], int] = {}
            for perm in perms:
                mat = [[0] * m for _ in range(m)]
                for u, pu in enumerate(perm):
                    mat[cell_of[pu]][cell_of[u]] += 1
                key = tuple(tuple(r) for r in mat)
                counts[key] = counts.get(key, 0) + 1

            num = 1
            for v in V:
                num *= math.factorial(v) ** 2
            for key, cnt in counts.items():
                den = 1
                for r in key:
                    for x in r:
                        den *= math.factorial(x)
                require(cnt * den == num, f"Multiplicity mismatch on V={V}, mat={key}")

            weights = [V[j] * (2**j) for j in range(m)]
            Z = sum(weights)
            p_dist = [w / Z for w in weights]

            for key in counts:
                n_mat = [list(r) for r in key]
                p_prime = [sum(n_mat[i][j] * p_dist[j] / V[j] for j in range(m)) for i in range(m)]
                dS = S_obs(p_prime, V) - S_obs(p_dist, V)
                require(dS >= -1e-13, f"Negative Delta S_obs={dS} on V={V}")

                kl = 0.0
                for i in range(m):
                    if p_prime[i] > 1e-15:
                        for j in range(m):
                            if n_mat[i][j] > 0:
                                q_ij = (n_mat[i][j] * p_dist[j] / V[j]) / p_prime[i]
                                u_ij = n_mat[i][j] / V[i]
                                kl += p_prime[i] * q_ij * math.log(q_ij / u_ij)
                err = abs(dS - kl)
                max_kl_err = max(max_kl_err, err)
                require(err < 1e-12, f"Retrodictive KL mismatch {err} on V={V}")

                is_wreath = all(
                    sum(1 for j in range(m) if n_mat[i][j] > 0) == 1
                    and V[i] == V[[j for j in range(m) if n_mat[i][j] > 0][0]]
                    for i in range(m)
                )
                if abs(dS) < 1e-12:
                    require(is_wreath, f"Zero production without wreath form on V={V}")
                else:
                    require(not is_wreath, f"Wreath matrix produced nonzero dS={dS}")
    print(
        f"[PASS] 1. Bijection multiplicity (incl. V=(3,2,2)->144 witness), retrodictive KL "
        f"(max_err={max_kl_err:.2e}), and wreath group verified (N <= 7)."
    )


def verify_quantized_gaps_exact_fraction() -> None:
    """Verify Theorems 2 and 3 in 100% exact Fraction arithmetic via R(c) = exp(V_a * Delta S / k_B)."""
    part_cnt = 0
    col_cnt = 0
    one = Fraction(1)
    two = Fraction(2)
    for N in range(2, 19):
        for V in partitions(N):
            if len(V) < 2:
                continue
            part_cnt += 1
            m = len(V)
            for a in range(m):
                Va = V[a]
                pos_R: list[Fraction] = []
                for col in enum_columns(V, Va):
                    col_cnt += 1
                    R = col_ratio_exact(col, V)
                    if all(col[i] in (0, V[i]) for i in range(m)):
                        require(R == one, f"Whole-cell union gave R={R} != 1")
                    else:
                        require(R >= two, f"Universal Landauer gap violated: R={R} < 2 on V={V}, col={col}")
                        partial = [i for i in range(m) if 0 < col[i] < V[i]]
                        is_binary_witness = len(partial) == 1 and V[partial[0]] == 2 and col[partial[0]] == 1
                        require((R == two) == is_binary_witness, f"Equality witness mismatch for R={R}, col={col}, V={V}")
                        pos_R.append(R)

                if a == 0 and pos_R:
                    actual_min_R = min(pos_R)
                    Vmin_other = V[1]
                    larger = [v for v in V if v > Va]
                    if Va == 1:
                        require(bool(larger), "Unexpected positive jump at Va=1 without V_+ < inf")
                        require(actual_min_R == Fraction(min(larger)), f"Va=1 min R mismatch on V={V}")
                    else:
                        cand_trans = (Fraction(Va, Va - 1) ** (Va - 1)) * Fraction(Vmin_other)
                        if larger:
                            cand_coh = Fraction(min(larger), Va) ** Va
                            expected_R = min(cand_coh, cand_trans)
                        else:
                            expected_R = cand_trans
                        require(
                            actual_min_R == expected_R,
                            f"Exact minimum gap mismatch on V={V}: got {actual_min_R}, expected {expected_R}",
                        )
    print(
        f"[PASS] 2. Universal (k_B ln 2)/V_a quantum and exact gap formula verified in exact Q arithmetic "
        f"({part_cnt} partitions, {col_cnt} columns)."
    )


def verify_crossover_and_coprimality() -> None:
    # 1. Symbolic truncated series in Q[L][[u]] / (u^3) for (1/(1 - u)) * exp(L u / (1 - u)):
    #    Represent polynomials in L as tuples of Fraction coefficients (c0, c1, c2, ...).
    def poly_add(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
        k = max(len(a), len(b))
        return tuple((a[i] if i < len(a) else Fraction(0)) + (b[i] if i < len(b) else Fraction(0)) for i in range(k))

    def poly_mul(a: tuple[Fraction, ...], b: tuple[Fraction, ...]) -> tuple[Fraction, ...]:
        out = [Fraction(0)] * (len(a) + len(b) - 1)
        for i, ca in enumerate(a):
            for j, cb in enumerate(b):
                out[i + j] += ca * cb
        return tuple(out)

    L_poly = (Fraction(0), Fraction(1))  # L
    one_poly = (Fraction(1),)  # 1
    # w(u) = L*u + L*u^2 + O(u^3) => exp(w) = 1 + L*u + (L + L^2/2)*u^2 + O(u^3)
    e0 = one_poly
    e1 = L_poly
    e2 = poly_add(L_poly, poly_mul((Fraction(1, 2),), poly_mul(L_poly, L_poly)))
    p0 = e0
    p1 = poly_add(e0, e1)
    p2 = poly_add(p1, e2)
    require(p0 == (Fraction(1),), f"Unexpected p0={p0}")
    require(p1 == (Fraction(1), Fraction(1)), f"Unexpected p1={p1}")  # 1 + L
    require(p2 == (Fraction(1), Fraction(2), Fraction(1, 2)), f"Unexpected p2={p2}")  # 1 + 2L + L^2/2

    # 2. Exact integer check of (V_a, V_min) = (2, 8) as unique strict-regime tie up to V_a = 1000:
    ties = []
    for Va in range(2, 1001):
        require(math.gcd(Va, Va - 1) == 1, f"Coprimality failed at Va={Va}")
        num = Va ** (2 * Va - 1)
        den = (Va - 1) ** (Va - 1)
        if num % den == 0:
            val = num // den
            # Exact integer (Va-1)-th root via binary search (zero floating-point reliance):
            lo, hi = 1, val
            while lo < hi:
                mid = (lo + hi) // 2
                if mid ** (Va - 1) < val:
                    lo = mid + 1
                else:
                    hi = mid
            if lo ** (Va - 1) == val:
                ties.append((Va, lo))
    require(ties == [(2, 8)], f"Unexpected strict-regime integer ties: {ties}")

    # 3. Tied-minimum witness V = (2, 2, 4) (V_a = V_{min, != a} = 2, V_+ = 4):
    R_coh_tied = Fraction(4, 2) ** 2
    R_trans_tied = (Fraction(2, 1) ** 1) * Fraction(2)
    require(R_coh_tied == R_trans_tied == Fraction(4), "Tied-minimum V=(2,2,4) tie check failed")
    print("[PASS] 3. Symbolic Q[L]-series critical-bath expansion, strict tie (2, 8), and tied V=(2,2,4) witness verified.")


def verify_counterexamples_and_rates() -> None:
    # 1. Dropping H(p') on V = (4, 2, 2) and dropping V_a = min_i V_i on V = (10, 9, 2) in exact Q:
    V_422 = [4, 2, 2]
    require(col_ratio_exact((0, 2, 2), V_422) == Fraction(1), "V=(4,2,2) split did not give Delta S_obs = 0")
    V_1092 = [10, 9, 2]
    R_fill = col_ratio_exact((0, 9, 1), V_1092)
    R_trans = col_ratio_exact((9, 0, 1), V_1092)
    require(R_fill == Fraction(2) and R_fill < R_trans, "V=(10,9,2) universal vs transposition ordering failed")

    # 2. Concrete 2-level unitary rotation U_theta on |0><0| gives h_2(sin^2 theta) -> 0+:
    theta = 1e-4
    s2 = math.sin(theta) ** 2
    dS_unitary = -s2 * math.log(s2) - (1.0 - s2) * math.log(1.0 - s2)
    asymp = 2.0 * (theta**2) * math.log(1.0 / theta) + (theta**2)
    require(0.0 < dS_unitary < 1e-6 and abs(dS_unitary - asymp) / asymp < 1e-7, "2-level unitary small-angle rate mismatch")

    # 3. Mixed initial macrostate distribution p_delta = (1/3 + delta, 2/3 - delta) on V = (1, 2) under pi = (1 2):
    #    n = ((0, 1), (1, 1)) maps p_delta to p'_delta = ((2/3 - delta)/2, 1/3 + delta + (2/3 - delta)/2)
    #                                                = (1/3 - delta/2, 2/3 + delta/2), giving O(delta^2) -> 0+.
    V_12 = [1, 2]
    delta = 1e-4
    p_mix = [1.0 / 3.0 + delta, 2.0 / 3.0 - delta]
    p_mix_prime = [0.5 * p_mix[1], p_mix[0] + 0.5 * p_mix[1]]
    dS_mix = S_obs(p_mix_prime, V_12) - S_obs(p_mix, V_12)
    require(0.0 < dS_mix < 1e-7 and dS_mix < math.log(2), f"Mixed-state gaplessness check failed: dS_mix={dS_mix}")
    print(f"[PASS] 4. Sharpness counterexamples, 2-level unitary rate ({dS_unitary:.2e}), and mixed-state gaplessness ({dS_mix:.2e}) verified.")


if __name__ == "__main__":
    print(f"Runtime: Python {sys.version.split()[0]} ({platform.platform()})")
    verify_permutations_and_retrodiction()
    verify_quantized_gaps_exact_fraction()
    verify_crossover_and_coprimality()
    verify_counterexamples_and_rates()
    print("ALL CHECKS PASSED.")
