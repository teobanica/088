#!/usr/bin/env python3
"""Independent exact checks for the first undetermined moments of pencils.

The proofs use polynomial identities and Cayley-Hamilton. These finite checks
verify the two-letter identities independently and confirm the lower bounds
for size 3 by full-column-rank tests. Only the latter tests require NumPy.
Run python3 thresholds.py or python3 thresholds.py --binary.
"""
from collections import Counter
from itertools import product
import sys


def necklace(word):
    return min(word[i:] + word[:i] for i in range(len(word)))


def cyclic_sums(poly):
    values = Counter()
    for word, coeff in poly.items():
        values[necklace(word)] += coeff
    return {word: c for word, c in values.items() if c}


def multiply(*polys):
    result = {"": 1}
    for poly in polys:
        terms = Counter()
        for u, c in result.items():
            for v, d in poly.items():
                terms[u + v] += c * d
        result = terms
    return result


def linear(p, a, q, b):
    return {w: a * p.get(w, 0) + b * q.get(w, 0) for w in set(p) | set(q)}


def bracket(p, q):
    return linear(multiply(p, q), 1, multiply(q, p), -1)


def trace_diagonal(cyclic, n):
    """Exact trace expansion at a diagonal a and a generic b.

    Monomials are recorded as the diagonal exponents of a and the sorted
    directed edges indexing the entries of b. By simultaneous similarity
    and density, a zero polynomial proves vanishing on all pairs.
    """
    coefficients = Counter()
    for word, c in cyclic.items():
        assert word.endswith("b")
        runs = [len(v) for v in word[:-1].split("b")]
        for path in product(range(n), repeat=len(runs)):
            diagonal = [0] * n
            for vertex, exponent in zip(path, runs):
                diagonal[vertex] += exponent
            edges = tuple(sorted(zip(path, path[1:] + path[:1])))
            coefficients[tuple(diagonal), edges] += c
    return {m: v for m, v in coefficients.items() if v}


def binary():
    a, b = {"a": 1}, {"b": 1}
    c = bracket(a, b)
    c2 = multiply(c, c)
    c3 = multiply(c2, c)
    c5 = multiply(c2, c3)
    p = linear(multiply(b, c, bracket(a, c2), c), 5, c5, -2)
    for n, poly in enumerate([c2, c3, p], start=1):
        cyclic = cyclic_sums(poly)
        assert cyclic
        if n == 3:
            assert cyclic["aaabababbb"] == -5
        assert not trace_diagonal(cyclic, n)
        assert trace_diagonal(cyclic, n + 1)
        degree = len(next(iter(cyclic)))
        print(f"size {n}, degree {degree}: {len(cyclic)} nonzero cyclic sums,"
              f" trace zero at size {n} and nonzero at size {n+1}")


def necklaces(shape):
    bag = list(shape)

    def visit(word=()):
        if not any(bag):
            if word == necklace(word):
                yield word
        else:
            for i, count in enumerate(bag):
                if count:
                    bag[i] -= 1
                    yield from visit(word + (i,))
                    bag[i] += 1
    return list(visit())


def full_rank(shape, expected):
    """Certify independence of traces in a multidegree modulo 1009.

    A nonzero integer minor modulo a prime certifies independence over C.
    Balanced multidegrees suffice. On the full tensor space let E replace
    one occurrence of letter i by j, summed over all positions, and F be
    its adjoint. Then FE - EF acts by count(i) - count(j), so E is injective
    when letter i occurs more often. Linear changes of variables preserve
    cyclic trace identities, hence so does E. Any putative identity can
    therefore be balanced by repeating this operation.
    """
    import numpy as np
    words = necklaces(shape)
    assert len(words) == expected
    p = 1009
    rng = np.random.default_rng(42)
    a = rng.integers(0, p, size=(len(shape), expected + 5, 3, 3), dtype=np.int64)
    matrix = np.empty((expected + 5, expected), dtype=np.int64)
    for index, word in enumerate(words):
        value = a[word[0]]
        for j in word[1:]:
            value = (value @ a[j]) % p
        matrix[:, index] = value.trace(axis1=1, axis2=2) % p
    for i in range(expected):
        nonzero = np.flatnonzero(matrix[i:, i])
        assert len(nonzero), (shape, i)
        j = i + nonzero[0]
        matrix[[i, j]] = matrix[[j, i]]
        matrix[i, i:] = matrix[i, i:] * pow(int(matrix[i, i]), -1, p) % p
        below = matrix[i+1:, i:]
        below[:] = (below - below[:, :1] * matrix[i, i:]) % p
    print(f"size 3, degree {sum(shape)}, multidegree {shape}:"
          f" rank {expected} of {expected} modulo {p}")


if __name__ == "__main__":
    binary()
    if "--binary" not in sys.argv:
        full_rank((2, 2, 2, 1, 1), 630)
        full_rank((3, 2, 2, 2), 840)
