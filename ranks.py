#!/usr/bin/env python3
"""Exact ranks over Q of projected return words in free products of involutions."""

from itertools import product
from math import gcd


def walks(N, k, stack=(), word=()):
    """The stack is the reduced prefix. One can erase at most k letters."""
    if len(stack) > k:
        return
    if not k:
        yield word
        return
    for a in range(N):
        s = stack[:-1] if stack[-1:] == (a,) else stack + (a,)
        yield from walks(N, k-1, s, word + (a,))


def column(word, s):
    """Expand the last letter as e_1 + ... + e_s."""
    return dict.fromkeys(product(*(range(s) if a == s else [a] for a in word)), 1)


def rank(N, k):
    """Fraction-free elimination. Sort columns by ascending support size."""
    s = N - 1
    words = sorted(walks(N, k), key=lambda w: w.count(s))
    pivots = {}
    for w in words:
        v = column(w, s)
        while v:
            i = min(v)
            if i not in pivots:
                pivots[i] = v
                break
            u = pivots[i]
            a, b = u[i], v[i]
            if a != 1:
                v = {j: a*x for j, x in v.items()}
            for j, x in u.items():
                v[j] = v.get(j, 0) - b*x
                if not v[j]:
                    del v[j]
            if abs(a) != 1 and v:
                d = gcd(*v.values())
                if d > 1:
                    v = {j: x//d for j, x in v.items()}
    return len(pivots), len(words)


if __name__ == '__main__':
    for N, top in [(3, 10), (4, 8), (5, 8)]:
        for k in range(2, top+1, 2):
            r, n = rank(N, k)
            print(f'N={N}, k={k}: {r}/{n}', flush=True)
