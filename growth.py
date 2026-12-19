#!/usr/bin/env python3
"""Sections 4-6. Dimensions of fixed spaces against the size of the target.

For a frame of size s the map P^{x k} cannot be injective on Fix_G(k) once
dim Fix_G(k) > s^k. We list the first degree at which this happens for the
groups of Theorems 5.2, 5.5 and 6.1, check the lower bound used for B'+ and
B#+, the Gram identity of Lemma 5.1 and the norm of the star of Theorem 5.5.
"""

from fractions import Fraction
from itertools import combinations
from math import comb
import numpy as np


def catalan(l):
    return comb(2*l, l)//(l + 1)


def first_degree(dim, s, top=400):
    for k in range(1, top):
        if dim(k) > s**k:
            return k, dim(k)
    return None


def tree_returns(N, k):
    """closed walks of length k from the root of the N-regular tree"""
    ways = {0: 1}
    for _ in range(k):
        new = {}
        for d, c in ways.items():
            if d == 0:
                new[1] = new.get(1, 0) + N*c
            else:
                new[d + 1] = new.get(d + 1, 0) + (N - 1)*c
                new[d - 1] = new.get(d - 1, 0) + c
        ways = new
    return ways.get(0, 0)


def nc_partitions(k):
    def rec(points):
        if not points:
            yield []
            return
        first, rest = points[0], points[1:]
        for size in range(len(rest) + 1):
            for others in combinations(rest, size):
                bounds = list(others) + [points[-1] + 1]
                gaps = [[y for y in rest if lo < y < hi]
                        for lo, hi in zip([first] + list(others), bounds)]

                def fill(i):
                    if i == len(gaps):
                        yield []
                        return
                    for part in rec(gaps[i]):
                        for more in fill(i + 1):
                            yield part + more
                for part in fill(0):
                    yield [[first] + list(others)] + part
    return list(rec(list(range(k))))


def blocks_of_join(n, parts):
    parent = list(range(n))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x
    for part in parts:
        for block in part:
            for x in block[1:]:
                parent[find(x)] = find(block[0])
    return len({find(x) for x in range(n)})


def fatten(p):
    """pairing on the doubled points: right of a vertex to left of its successor"""
    out = []
    for block in p:
        for a, b in zip(block, block[1:] + block[:1]):
            out.append([2*a + 1, 2*b])
    return out


if __name__ == '__main__':
    print('first degree k with dim Fix_G(k) > s^k:')
    rows = [('O_N^+ (N>=2), s=1', lambda k: catalan(k//2) if k % 2 == 0 else 0, 1),
            ('B_N^+ (N>=3), s=2', lambda k: sum(comb(k, 2*j)*catalan(j) for j in range(k//2 + 1)), 2),
            ('H_N^+ (N>=4), s=2', lambda k: comb(3*k//2, k//2)//(k + 1) if k % 2 == 0 else 0, 2),
            ('S_N^+ (N>=4), s=3', catalan, 3),
            ('diag(1,1,O^+), s=3', lambda k: sum(comb(k, 2*j)*2**(k - 2*j)*catalan(j) for j in range(k//2 + 1)), 3)]
    for N in range(3, 7):
        rows.append((f'dual of Z_2^(*{N}), s={N - 1}', lambda k, N=N: tree_returns(N, k), N - 1))
    for name, dim, s in rows:
        res = first_degree(dim, s)
        print(f'   {name:22s}:', 'none below 400' if res is None else f'k = {res[0]}')

    for m in range(1, 60):
        lower = sum(comb(2*m - j, j)*catalan(m - j) for j in range(m + 1))
        assert lower*(m + 1)*(2*m + 1) >= 5**m
    res = first_degree(lambda k: sum(comb(k - j, j)*catalan(k//2 - j) for j in range(k//2 + 1))
                       if k % 2 == 0 else 0, 2)
    print(f"   B'_N^+, B#_N^+ (N>=3), s=2, tilings of Theorem 5.5: k = {res[0]}")
    print('the bound 5^m/((m+1)(2m+1)) of Theorem 5.5 holds for m < 60')

    for k in range(1, 6):                          # Lemma 5.1
        parts = nc_partitions(k)
        assert len(parts) == catalan(k)
        for p in parts:
            for q in parts:
                loops = blocks_of_join(2*k, [fatten(p), fatten(q)])
                assert loops == k - len(p) - len(q) + 2*blocks_of_join(k, [p, q])
    print('Lemma 5.1: loops of the fattened pairings = k - |p| - |q| + 2|p v q| for k <= 5')

    arms = (1, 2, 6)                                 # star of Theorem 5.5
    n = 1 + sum(arms)
    A, pos = np.zeros((n, n)), 1
    for L in arms:
        prev = 0
        for _ in range(L):
            A[prev, pos] = A[pos, prev] = 1
            prev, pos = pos, pos + 1
    assert Fraction(1, 2) + Fraction(2, 3) + Fraction(6, 7) > 2
    print('star with arms 1,2,6: norm %.6f > 2; arms 1,2,5: norm %.6f' % (
        np.linalg.eigvalsh(A)[-1], 2.0))
    A5 = A[:-1, :-1]
    assert abs(np.linalg.eigvalsh(A5)[-1] - 2) < 1e-12
