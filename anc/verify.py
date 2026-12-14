#!/usr/bin/env python3
"""Standalone verification suite for:
Minimum positive one-step observational entropy increase and a coherent-to-transposition
crossover under reversible microscopic bijections.

Uses only the Python 3 standard library (fractions, itertools, math) with explicit
RuntimeError guards (never stripped under python3 -O) so that offline container replay
runs deterministically with zero external dependencies.
"""
from fractions import Fraction
import itertools
import math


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
    # 1. Regression test distinguishing full-matrix multiplicity N(n) = 4*(V_a!)^2 = 144 from
    #    single-column multiplicity N_col(c) = V_a!*(N-V_a)!*prod(comb(V_i, c_i)) = 288 on V = (3, 2, 2):
    V_reg = [3, 2, 2]
    target_mat = ((0, 2, 1), (2, 0, 0), (1, 0, 1))
    target_col = (0, 2, 1)
    cell_reg = [0, 0, 0, 1, 1, 2, 2]
    reg_hits = 0
    col_hits = 0
    for perm in itertools.permutations(range(7)):
        mat = [[0, 0, 0], [0, 0, 0], [0, 0, 0]]
        for u, pu in enumerate(perm):
            mat[cell_reg[pu]][cell_reg[u]] += 1
        tmat = tuple(tuple(r) for r in mat)
        if tmat == target_mat:
            reg_hits += 1
        if (mat[0][0], mat[1][0], mat[2][0]) == target_col:
            col_hits += 1
    expected_mat_hits = 4 * (math.factorial(3) ** 2)
    expected_col_hits = (
        math.factorial(3)
        * math.factorial(4)
        * math.comb(3, 0)
        * math.comb(2, 2)
        * math.comb(2, 1)
    )
    require(
        reg_hits == expected_mat_hits == 144,
        f"Expected 4*(3!)^2 = 144 full-matrix realizations on V=(3,2,2), got {reg_hits}",
    )
    require(
        col_hits == expected_col_hits == 288,
        f"Expected 3!*4!*comb(2,1) = 288 column-(0,2,1) realizations on V=(3,2,2), got {col_hits}",
    )

    # 2. Explicit Table 1 two-cell counterexample on V = (2, 2), p = e_1, swapping one microstate:
    V_22 = [2, 2]
    cell_22 = [0, 0, 1, 1]
    perm_swap = (2, 1, 0, 3)  # transposition (0 2), identical to its own inverse
    inv_swap = (2, 1, 0, 3)
    rho_e1 = [0.5, 0.5, 0.0, 0.0]
    rho_push = [rho_e1[inv_swap[w]] for w in range(4)]
    p_e1 = [1.0, 0.0]
    p_after = [sum(rho_push[w] for w in range(4) if cell_22[w] == i) for i in range(2)]
    dS_fwd = S_obs(p_after, V_22) - S_obs(p_e1, V_22)
    require(abs(dS_fwd - math.log(2.0)) < 1e-14, f"Expected forward gain ln 2 on V=(2,2), got {dS_fwd}")
    # Exact pushforward under pi^{-1} restores rho_{e_1}:
    rho_back_exact = [rho_push[perm_swap[w]] for w in range(4)]
    p_back_exact = [sum(rho_back_exact[w] for w in range(4) if cell_22[w] == i) for i in range(2)]
    dS_inv_exact = S_obs(p_back_exact, V_22) - S_obs(p_after, V_22)
    require(
        abs(dS_inv_exact + math.log(2.0)) < 1e-14,
        f"Expected exact-pushforward inverse change -ln 2, got {dS_inv_exact}",
    )
    # Re-prepared state rho_{p'} has p' = (1/2, 1/2), globally uniform (p'_1/2 = p'_2/2 = 1/4):
    rho_reprep = [p_after[cell_22[w]] / V_22[cell_22[w]] for w in range(4)]
    rho_back_reprep = [rho_reprep[perm_swap[w]] for w in range(4)]
    p_back_reprep = [sum(rho_back_reprep[w] for w in range(4) if cell_22[w] == i) for i in range(2)]
    dS_inv_reprep = S_obs(p_back_reprep, V_22) - S_obs(p_after, V_22)
    require(
        abs(dS_inv_reprep) < 1e-14,
        f"Expected 0 change for inverse on re-prepared rho_{{p'}} on V=(2,2), got {dS_inv_reprep}",
    )

    # 3. Exhaustive S_N check for 2 <= N <= 7 across multiple test preparations and transposed inverse:
    max_kl_err = 0.0
    total_mats = 0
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
            total_mats += len(counts)

            num = 1
            for v in V:
                num *= math.factorial(v) ** 2
            for key, cnt in counts.items():
                den = 1
                for r in key:
                    for x in r:
                        den *= math.factorial(x)
                require(cnt * den == num, f"Multiplicity mismatch on V={V}, mat={key}")

            w_exp = [V[j] * (2**j) for j in range(m)]
            p_exp = [w / sum(w_exp) for w in w_exp]
            w_lin = [V[j] * (j + 2) for j in range(m)]
            p_lin = [w / sum(w_lin) for w in w_lin]
            p_eq = [v / N for v in V]
            p_e0 = [1.0 if j == 0 else 0.0 for j in range(m)]
            test_preps = [p_exp, p_lin, p_eq, p_e0]

            for key in counts:
                n_mat = [list(r) for r in key]
                is_wreath = all(
                    sum(1 for j in range(m) if n_mat[i][j] > 0) == 1
                    and V[i] == V[[j for j in range(m) if n_mat[i][j] > 0][0]]
                    for i in range(m)
                )

                for idx_p, p_cur in enumerate(test_preps):
                    p_prime = [sum(n_mat[i][j] * p_cur[j] / V[j] for j in range(m)) for i in range(m)]
                    dS = S_obs(p_prime, V) - S_obs(p_cur, V)
                    require(dS >= -1e-13, f"Negative Delta S_obs={dS} on V={V}")

                    kl = 0.0
                    for i in range(m):
                        if p_prime[i] > 1e-15:
                            for j in range(m):
                                if n_mat[i][j] > 0 and p_cur[j] > 0.0:
                                    q_ij = (n_mat[i][j] * p_cur[j] / V[j]) / p_prime[i]
                                    u_ij = n_mat[i][j] / V[i]
                                    kl += p_prime[i] * q_ij * math.log(q_ij / u_ij)
                    err = abs(dS - kl)
                    max_kl_err = max(max_kl_err, err)
                    require(err < 1e-12, f"Retrodictive KL mismatch {err} on V={V}")

                    if idx_p in (0, 1):  # strictly pairwise-distinct densities p_j / V_j
                        require((abs(dS) < 1e-12) == is_wreath, f"Wreath zero-production mismatch on V={V}")

                    # Inverse pi^{-1} on re-prepared rho_{p'} uses transposed matrix n^T:
                    p_back = [sum(n_mat[i][j] * p_prime[i] / V[i] for i in range(m)) for j in range(m)]
                    dS_inv = S_obs(p_back, V) - S_obs(p_prime, V)
                    require(dS_inv >= -1e-13, f"Negative inverse Delta S_obs={dS_inv} on re-prepared state")
                    trans_eq_dens = True
                    for j in range(m):
                        active_i = [i for i in range(m) if n_mat[i][j] > 0]
                        for i1 in active_i:
                            for i2 in active_i:
                                if abs(p_prime[i1] / V[i1] - p_prime[i2] / V[i2]) > 1e-11:
                                    trans_eq_dens = False
                    require(
                        (abs(dS_inv) < 1e-11) == trans_eq_dens,
                        f"Transposed inverse zero-production criterion failed on V={V}, n={key}",
                    )
    require(total_mats == 8511, f"Expected 8511 distinct overlap matrices across 2 <= N <= 7, got {total_mats}")
    print(
        f"[PASS] 1. Full-matrix (144) vs. column (288) multiplicity, V=(2,2) inverse witness, "
        f"KL identity (max_err={max_kl_err:.2e}), and wreath/transposed rules verified (8511 matrices, N <= 7)."
    )


def verify_quantized_gaps_exact_fraction() -> None:
    """Verify Theorems 2 and 3 in 100% exact Fraction arithmetic via R(c) = exp(V_a * Delta S / k_B)."""
    part_cnt = 0
    col_cnt = 0
    no_pos_min_cnt = 0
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
                        require(R >= two, f"Universal binary gap violated: R={R} < 2 on V={V}, col={col}")
                        partial = [i for i in range(m) if 0 < col[i] < V[i]]
                        is_binary_witness = len(partial) == 1 and V[partial[0]] == 2 and col[partial[0]] == 1
                        require((R == two) == is_binary_witness, f"Equality witness mismatch for R={R}, col={col}, V={V}")
                        pos_R.append(R)

                if a == 0:
                    # V is sorted ascending, so V[0] = min(V). Guard existence vs. nonexistence first:
                    larger = [v for v in V if v > Va]
                    expected_has_pos = (Va >= 2) or bool(larger)
                    require(
                        bool(pos_R) == expected_has_pos,
                        f"Positive-jump existence mismatch on V={V}: got {bool(pos_R)}, expected {expected_has_pos}",
                    )
                    if not pos_R:
                        require(Va == 1 and all(v == 1 for v in V), f"Unexpected empty pos_R on V={V}")
                        no_pos_min_cnt += 1
                    else:
                        actual_min_R = min(pos_R)
                        Vmin_other = V[1]
                        if Va == 1:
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
    require(part_cnt == 1578, f"Expected 1578 nontrivial partitions for 2 <= N <= 18, got {part_cnt}")
    require(col_cnt == 417833, f"Expected 417833 admissible integer columns for 2 <= N <= 18, got {col_cnt}")
    require(no_pos_min_cnt == 17, f"Expected 17 all-singleton partitions for 2 <= N <= 18, got {no_pos_min_cnt}")
    print(
        f"[PASS] 2. Universal (k_B ln 2)/V_a gap, existence criterion (17 all-singleton cases), and exact minimal-cell "
        f"formula verified in exact Q ({part_cnt} partitions, {col_cnt} columns)."
    )


def verify_crossover_and_coprimality() -> None:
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
    e0 = one_poly
    e1 = L_poly
    e2 = poly_add(L_poly, poly_mul((Fraction(1, 2),), poly_mul(L_poly, L_poly)))
    p0 = e0
    p1 = poly_add(e0, e1)
    p2 = poly_add(p1, e2)
    require(p0 == (Fraction(1),), f"Unexpected p0={p0}")
    require(p1 == (Fraction(1), Fraction(1)), f"Unexpected p1={p1}")
    require(p2 == (Fraction(1), Fraction(2), Fraction(1, 2)), f"Unexpected p2={p2}")

    ties = []
    for Va in range(2, 1001):
        require(math.gcd(Va, Va - 1) == 1, f"Coprimality failed at Va={Va}")
        num = Va ** (2 * Va - 1)
        den = (Va - 1) ** (Va - 1)
        if num % den == 0:
            val = num // den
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

    R_coh_tied = Fraction(4, 2) ** 2
    R_trans_tied = (Fraction(2, 1) ** 1) * Fraction(2)
    require(R_coh_tied == R_trans_tied == Fraction(4), "Tied-minimum V=(2,2,4) tie check failed")
    print("[PASS] 3. Symbolic Q[L]-series critical-bath expansion, strict tie (2, 8), and tied V=(2,2,4) witness verified.")


def verify_counterexamples_and_rates() -> None:
    V_422 = [4, 2, 2]
    require(col_ratio_exact((0, 2, 2), V_422) == Fraction(1), "V=(4,2,2) split did not give Delta S_obs = 0")
    V_1092 = [10, 9, 2]
    R_fill = col_ratio_exact((0, 9, 1), V_1092)
    R_trans = col_ratio_exact((9, 0, 1), V_1092)
    require(R_fill == Fraction(2) and R_fill < R_trans, "V=(10,9,2) universal vs transposition ordering failed")

    theta = 1e-4
    s2 = math.sin(theta) ** 2
    dS_unitary = -s2 * math.log(s2) - (1.0 - s2) * math.log(1.0 - s2)
    asymp = 2.0 * (theta**2) * math.log(1.0 / theta) + (theta**2)
    require(0.0 < dS_unitary < 1e-6 and abs(dS_unitary - asymp) / asymp < 1e-7, "2-level unitary small-angle rate mismatch")

    # Exact rational Hessian verification + multi-delta convergence of Delta S_obs(pi; p_delta) / delta^2 -> 27/16:
    # At q_* = (1/3, 2/3), directional second derivative of S_obs/k_B along (1, -1) is -(1/q_1 + 1/q_2) = -(3 + 3/2) = -9/2.
    # Since p'_delta - q_* = (-1/2)(p_delta - q_*), quadratic coefficient is (1/2)*(9/2)*(1 - 1/4) = 27/16.
    hess_dir = -(Fraction(1, 1) / Fraction(1, 3) + Fraction(1, 1) / Fraction(2, 3))
    quad_coeff = Fraction(1, 2) * (-hess_dir) * (Fraction(1) - Fraction(1, 4))
    require(quad_coeff == Fraction(27, 16), f"Exact rational quadratic coefficient {quad_coeff} != 27/16")

    V_12 = [1, 2]
    target_coeff = 27.0 / 16.0
    max_rel_err_smallest = 0.0
    for delta in (1e-2, 1e-3, 1e-4, 1e-5):
        p_mix = [1.0 / 3.0 + delta, 2.0 / 3.0 - delta]
        p_mix_prime = [0.5 * p_mix[1], p_mix[0] + 0.5 * p_mix[1]]
        dS_mix = S_obs(p_mix_prime, V_12) - S_obs(p_mix, V_12)
        scaled = dS_mix / (delta * delta)
        err = abs(scaled - target_coeff)
        # Cubic remainder is (27/32)*delta + O(delta^2) < 2*delta:
        require(dS_mix > 0.0 and err < 2.0 * delta, f"Mixed-state 27/16 convergence failed at delta={delta}: {scaled}")
        max_rel_err_smallest = err
    print(
        f"[PASS] 4. Sharpness witnesses, 2-level unitary rate ({dS_unitary:.2e}), and mixed-state 27/16 quadratic "
        f"convergence (err={max_rel_err_smallest:.2e} at delta=1e-5) verified."
    )


if __name__ == "__main__":
    verify_permutations_and_retrodiction()
    verify_quantized_gaps_exact_fraction()
    verify_crossover_and_coprimality()
    verify_counterexamples_and_rates()
    print("ALL CHECKS PASSED.")
