#!/usr/bin/env python3
"""Theorem 8.3. The single cumulant of order 4h for G_{N,h}.

D is the cyclic sum of xi_h - xi_1^{x h}. We cap its legs after the first
4 in successive pairs, as in the proof, and obtain a combination of the
4-block and the 2 noncrossing pairings with coefficients polynomial in N.
The coefficient of the 4-block must be nonzero. We compare with dense
tensors for N = 3, h = 2, where we also check that D is cyclic, real,
invariant under reversal and that it vanishes on lines.
"""

from itertools import product
import numpy as np
from category import canon, pi


def cap_all(word):
    """cap the positions 5,6 then 7,8, ...; returns (word on 4 points, power of N)"""
    w, power = list(word), 0
    while len(w) > 4:
        a, b = w[4], w[5]
        if a == b:
            if w.count(a) == 2:
                power += 1
        else:
            w = [a if c == b else c for c in w]
        w = w[:4] + w[6:]
    return canon(w), power


def capped(word):
    """formal capping of the cyclic sum of a partition vector"""
    out = {}
    for j in range(len(word)):
        rot = word[j:] + word[:j]
        small, power = cap_all(rot)
        out.setdefault(small, {})
        out[small][power] = out[small].get(power, 0) + 1
    return out


def evaluate(poly, N):
    return sum(c*N**p for p, c in poly.items())


def show(poly):
    return ' + '.join(('%d N^%d' % (c, p)) for p, c in sorted(poly.items(), reverse=True))


def vector(word, N):
    k = len(word)
    t = np.zeros((N,)*k)
    for colors in product(range(N), repeat=max(word) + 1):
        t[tuple(colors[c] for c in word)] = 1
    return t


if __name__ == '__main__':
    names = {(0, 0, 0, 0): '4-block', (0, 0, 1, 1): 'aabb', (0, 1, 1, 0): 'abba'}
    for h in (2, 3, 4, 5):
        first = capped(pi(h))
        second = capped(canon([x for b in range(h) for x in (b,)*4]))
        assert set(first) | set(second) <= set(names)
        print(f'h = {h}: coefficient of the 4-block after capping:')
        print('   from xi_h:       ' + show(first.get((0, 0, 0, 0), {0: 0})))
        print('   from xi_1^(x h): ' + show(second[(0, 0, 0, 0)]))
        for N in range(3, 12):
            a = evaluate(first.get((0, 0, 0, 0), {}), N)
            b = evaluate(second[(0, 0, 0, 0)], N)
            assert a <= 4*N**(h - 2) and b >= h*N**(h - 1) and a != b

    N, h = 3, 2
    D = np.zeros((N,)*(4*h))
    xi_h, xi_1 = vector(pi(h), N), vector(canon((0, 0, 0, 0, 1, 1, 1, 1)), N)
    n = 4*h
    for j in range(n):
        D += np.moveaxis(xi_h - xi_1, range(n), [(a + j) % n for a in range(n)])
    assert np.allclose(np.moveaxis(D, range(n), [(a + 1) % n for a in range(n)]), D)
    assert np.allclose(np.transpose(D), D) and np.abs(D).max() > 0
    rng = np.random.default_rng(7)
    for _ in range(5):
        t, v = rng.standard_normal(N), D
        for _ in range(n):
            v = np.tensordot(t, v, axes=(0, 0))
        assert abs(v) < 1e-9
    dense = np.einsum('abcdeeff->abcd', D)
    first, second = capped(pi(h)), capped(canon((0, 0, 0, 0, 1, 1, 1, 1)))
    formal = sum((evaluate(first.get(w, {}), N) - evaluate(second.get(w, {}), N))*vector(w, N)
                 for w in names)
    assert np.allclose(dense, formal)
    print('N = 3, h = 2: D is cyclic, real, invariant under reversal, vanishes on lines,')
    print('              and the formal capping agrees with the dense computation')
