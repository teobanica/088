#!/usr/bin/env python3
"""Check the first-level cumulant and the short-walk dimension formulas."""

from itertools import product
from math import comb
from single import capped


def coefficient(pattern, word):
    """Coefficient of a single partition vector."""
    return all(word[i] == word[j] for i, x in enumerate(pattern)
               for j, y in enumerate(pattern) if x == y)


def cyclic(pattern, word):
    return sum(coefficient(pattern[i:] + pattern[:i], word)
               for i in range(len(pattern)))


def check_six():
    for word in product(range(2), repeat=6):
        assert (4*coefficient('aaaaaa', word) - cyclic('aaaabb', word)
                + coefficient('aabbcc', word) + coefficient('abbcca', word)) == 0
    print('N = 2: the cyclic identity in degree 6 holds on all 64 words.')


def check_eight():
    a, b, c = (0, 0, 0, 0), (0, 0, 1, 1), (0, 1, 1, 0)
    assert capped('aaaabbcc') == {a: {2: 1, 0: 2}, b: {1: 3}, c: {0: 2}}
    assert capped('aabbaacc') == {a: {0: 2}, b: {1: 4}, c: {0: 2}}
    print('Degree 8: the capped difference is N^2 xi_aaaa - N xi_aabb.')


def check_bounds():
    print('s  least N by the star  least N by the radius-2 ball')
    for s in range(1, 13):
        m = comb(s+1, 2)
        d = comb(m+1, 2) - comb(s+3, 4)
        assert 12*d == s*s*(s*s-1)
        n = next(n for n in range(s+1, m+2) if comb(n, 2) > d)
        print('%2d%14d%26d' % (s, m+1, n))


if __name__ == '__main__':
    check_six()
    check_eight()
    check_bounds()
