#!/usr/bin/env python3
"""Standalone verification suite for:
Quantized entropy production and a sharp coherent-to-transposition phase transition under
reversible microscopic bijections.

Uses only the Python 3 standard library (fractions, itertools, math) so that offline
container replay runs with zero external dependencies.
"""
from fractions import Fraction
import itertools
import math


def S_obs(p, V):
    total = 0.0
    for pi, Vi in zip(p, V):
        if pi > 1e-15:
            total += pi * math.log(Vi / pi)
    return total


def partitions(n, min_val=1):
    if n == 0:
        yield []
        return
    for first in range(min_val, n + 1):
        for rest in partitions(n - first, first):
            yield [first] + rest


def enum_columns(V, target):
    m = len(V)

    def rec(idx, rem):
        if idx == m - 1:
            if 0 <= rem <= V[idx]:
                yield (rem,)
            return
        rem_cap = sum(V[idx + 1 :])
        for take in range(max(0, rem - rem_cap), min(V[idx], rem) + 1):
            for tail in rec(idx + 1, rem - take):
                yield (take,) + tail

    return rec(0, target)


def verify_permutations_and_retrodiction():
    for N in range(2, 8):
        perms = list(itertools.permutations(range(N)))
        for V in partitions(N):
            if len(V) < 2:
                continue
            m = len(V)
            cell_of = []
            for idx, v in enumerate(V):
                cell_of.extend([idx] * v)

            counts = {}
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
                assert cnt == num // den

            weights = [V[j] * (2**j) for j in range(m)]
            Z = sum(weights)
            p_dist = [w / Z for w in weights]

            for key in counts:
                n_mat = [list(r) for r in key]
                p_prime = [sum(n_mat[i][j] * p_dist[j] / V[j] for j in range(m)) for i in range(m)]
                dS = S_obs(p_prime, V) - S_obs(p_dist, V)
                assert dS >= -1e-13

                kl = 0.0
                for i in range(m):
                    if p_prime[i] > 1e-15:
                        for j in range(m):
                            if n_mat[i][j] > 0:
                                q_ij = (n_mat[i][j] * p_dist[j] / V[j]) / p_prime[i]
                                u_ij = n_mat[i][j] / V[i]
                                kl += p_prime[i] * q_ij * math.log(q_ij / u_ij)
                assert abs(dS - kl) < 1e-12

                is_wreath = all(
                    sum(1 for j in range(m) if n_mat[i][j] > 0) == 1
                    and V[i] == V[[j for j in range(m) if n_mat[i][j] > 0][0]]
                    for i in range(m)
                )
                if abs(dS) < 1e-12:
                    assert is_wreath
                else:
                    assert not is_wreath
    print("[OK] 1. Bijection multiplicity, retrodictive KL identity, and wreath group verified (N <= 7).")


def verify_quantized_gaps():
    part_cnt = 0
    col_cnt = 0
    for N in range(2, 19):
        for V in partitions(N):
            if len(V) < 2:
                continue
            part_cnt += 1
            m = len(V)
            for a in range(m):
                Va = V[a]
                pos = []
                for col in enum_columns(V, Va):
                    col_cnt += 1
                    dS = sum((col[i] / Va) * math.log(V[i] / col[i]) for i in range(m) if col[i] > 0)
                    if all(col[i] in (0, V[i]) for i in range(m)):
                        assert abs(dS) < 1e-13
                    else:
                        assert dS >= math.log(2) / Va - 1e-13
                        if abs(dS - math.log(2) / Va) < 1e-12:
                            partial = [i for i in range(m) if 0 < col[i] < V[i]]
                            assert len(partial) == 1 and V[partial[0]] == 2 and col[partial[0]] == 1
                        pos.append(dS)

                if a == 0 and pos:
                    actual_min = min(pos)
                    Vmin_other = V[1]
                    larger = [v for v in V if v > Va]
                    cand_coh = math.log(min(larger) / Va) if larger else float("inf")
                    cand_swp = (
                        ((Va - 1) * math.log(Va / (Va - 1)) + math.log(Vmin_other)) / Va
                        if Va >= 2
                        else float("inf")
                    )
                    assert abs(actual_min - min(cand_coh, cand_swp)) < 1e-12
    print(f"[OK] 2. Universal ln(2)/V_a quantum and exact gap formula verified ({part_cnt} partitions, {col_cnt} columns).")


def verify_crossover_and_coprimality():
    # 1. Exact rational truncated power series check of:
    #    (1/(1 - u)) * exp(L * u / (1 - u)) = 1 + (L + 1)*u + (L^2/2 + 2*L + 1)*u^2 + O(u^3),
    # so dividing by u gives 1/u + (L + 1) + u*(L^2/2 + 2*L + 1) + O(u^2).
    for L in (Fraction(1), Fraction(3, 2), Fraction(7, 3), Fraction(5)):
        # w(u) = L*u/(1 - u) = L*u + L*u^2 + O(u^3)
        w1, w2 = L, L
        # exp(w) = 1 + w + w^2/2 + O(u^3) = 1 + w1*u + (w2 + w1^2/2)*u^2 + O(u^3)
        e0, e1, e2 = Fraction(1), w1, w2 + (w1 * w1) / 2
        # Multiply by 1/(1 - u) = 1 + u + u^2 + O(u^3):
        p0 = e0
        p1 = e0 + e1
        p2 = e0 + e1 + e2
        assert p0 == Fraction(1)
        assert p1 == L + 1
        assert p2 == (L * L) / 2 + 2 * L + 1

    # 2. Exact integer check of (V_a, V_min) = (2, 8) as the unique integer coexistence point up to V_a = 1000:
    ties = []
    for Va in range(2, 1001):
        assert math.gcd(Va, Va - 1) == 1
        num = Va ** (2 * Va - 1)
        den = (Va - 1) ** (Va - 1)
        if num % den == 0:
            val = num // den
            root = round(val ** (1.0 / (Va - 1)))
            if root ** (Va - 1) == val:
                ties.append((Va, root))
    assert ties == [(2, 8)]
    print("[OK] 3. Exact rational critical-bath expansion and unique integer tie (2, 8) verified.")


def verify_counterexamples():
    V = [4, 2, 2]
    p0 = [1.0, 0.0, 0.0]
    p1 = [0.0, 0.5, 0.5]
    dS_boltz = sum(p1[i] * math.log(V[i]) for i in range(3)) - sum(p0[i] * math.log(V[i]) for i in range(3))
    dH = -sum(p1[i] * math.log(p1[i]) for i in range(1, 3))
    assert abs(dS_boltz + math.log(2)) < 1e-14
    assert abs(dS_boltz + dH) < 1e-14

    dS_fill = (9 / 10) * math.log(9 / 9) + (1 / 10) * math.log(2 / 1)
    dS_trans = (9 / 10) * math.log(10 / 9) + (1 / 10) * math.log(2 / 1)
    assert abs(dS_fill - math.log(2) / 10) < 1e-14
    assert dS_fill < dS_trans
    print("[OK] 4. All sharpness counterexamples verified.")


if __name__ == "__main__":
    verify_permutations_and_retrodiction()
    verify_quantized_gaps()
    verify_crossover_and_coprimality()
    verify_counterexamples()
    print("ALL CHECKS PASSED.")
