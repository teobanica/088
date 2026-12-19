#!/usr/bin/env python3
"""Section 2. The volume form.

Checks Lemma 2.1 (B^*B = (N-2)!(1 - flip)), the vectors w of Theorem 2.2
(cyclic, fixed by conjugate reversal, contraction to the volume tensor),
the case N = 2, the least degree n(N) for small N by listing the invariants
of determinant type, and the moment -2 lambda in dimension 4.
"""

from itertools import combinations, permutations
from math import factorial
import numpy as np


def sign(perm):
    perm, s = list(perm), 1
    for i in range(len(perm)):
        while perm[i] != i:
            j = perm[i]
            perm[i], perm[j] = perm[j], perm[i]
            s = -s
    return s


def epsilon(N):
    e = np.zeros((N,)*N)
    for p in permutations(range(N)):
        e[p] = sign(p)
    return e


def rotate(t, j=1):
    """cyclic rotation: leg a goes to position a + j"""
    return np.moveaxis(t, range(t.ndim), [(a + j) % t.ndim for a in range(t.ndim)])


def cyclic_sum(t):
    return sum(rotate(t, j) for j in range(t.ndim))


def theta(t):
    return np.conj(np.transpose(t))            # reverses all the legs


def tensor(*factors):
    out = factors[0]
    for f in factors[1:]:
        out = np.tensordot(out, f, axes=0)
    return out


def determinant_type(N, k):
    """the tensors sigma(eps x T^m), with T on chosen pairs, eps on the rest"""
    eps, T, out = epsilon(N), np.eye(N), []
    m = (k - N)//2

    def pairings(points):
        if not points:
            yield []
            return
        a = points[0]
        for b in points[1:]:
            rest = [x for x in points if x not in (a, b)]
            for more in pairings(rest):
                yield [(a, b)] + more
    for chosen in combinations(range(k), 2*m):
        rest = [x for x in range(k) if x not in chosen]
        for pairs in pairings(list(chosen)):
            t = tensor(eps, *[T]*m)
            order = rest + [x for pr in pairs for x in pr]
            out.append(np.moveaxis(t, range(k), order))
    return out


def cyclic_rank(N, k):
    vecs = determinant_type(N, k)
    M = np.array([cyclic_sum(v).ravel() for v in vecs])
    return len(vecs), np.linalg.matrix_rank(M, tol=1e-8)


if __name__ == '__main__':
    for N in range(2, 6):
        eps = epsilon(N)
        B = np.einsum('ji...->...ij', eps).reshape(N**(N - 2), N*N)
        flip = np.eye(N*N).reshape(N, N, N, N).transpose(1, 0, 2, 3).reshape(N*N, N*N)
        assert np.allclose(B.T @ B, factorial(N - 2)*(np.eye(N*N) - flip))
    print('Lemma 2.1: B^*B = (N-2)!(1 - flip) for N = 2,...,5')

    e3 = epsilon(3)
    assert np.isclose(np.linalg.norm(e3.reshape(3, 9), 2), np.sqrt(2))
    print('N = 3: the cut of the volume tensor has norm sqrt 2')

    for N in (3, 5):
        w = (-1j)**((N - 1)//2)*epsilon(N)
        assert np.allclose(theta(w), w) and np.allclose(rotate(w), w)
    for N in (4, 6):
        eps, T = epsilon(N), np.eye(N)
        C = cyclic_sum(tensor(T, eps))
        w = (-1j)**(N//2)*C
        assert np.allclose(theta(w), w) and np.allclose(rotate(w), w)
        assert np.allclose(np.einsum('ii...->...', C), (N - 2)*eps)
    print('Theorem 2.2: w cyclic and fixed by conjugate reversal for N = 3,4,5,6;')
    print('             contraction (N-2) eps for N = 4,6')
    assert np.allclose(np.einsum('ii...->...', cyclic_sum(tensor(np.eye(2), epsilon(2)))), 0)

    a, b = np.array([1, 1j])/np.sqrt(2), np.array([1, -1j])/np.sqrt(2)
    word = lambda s: tensor(*[a if c == 'a' else b for c in s])
    w = cyclic_sum(word('aababb') - word('bbabaa'))
    assert np.allclose(theta(w), w) and np.allclose(rotate(w), w)
    rng = np.random.default_rng(1)
    for _ in range(5):
        t = rng.uniform(0, 2*np.pi)
        R = np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])
        g = w
        for leg in range(6):
            g = np.moveaxis(np.tensordot(R, g, axes=(1, leg)), 0, leg)
        assert np.allclose(g, w)
        xi = np.array([np.cos(t), np.sin(t)])
        v = w
        for leg in range(6):
            v = np.tensordot(xi, v, axes=(0, 0))
        assert abs(v) < 1e-12
    assert np.allclose(np.einsum('iijj...->...', w), -1j*epsilon(2))
    print('N = 2: w = C(aababb - bbabaa) is fixed by rotations, vanishes on lines,')
    print('       and contracts to ab - ba = -i eps')

    print('cyclic invariants of determinant type (number of tensors, rank after cyclic sum):')
    for N, k in ((2, 2), (2, 4), (2, 6), (3, 3), (4, 4), (4, 6), (5, 5), (6, 6)):
        n, r = cyclic_rank(N, k)
        print(f'   N={N} degree {k}: {n:3d} tensors, rank {r}')
    assert [cyclic_rank(*x)[1] > 0 for x in ((2, 2), (2, 4), (2, 6), (3, 3), (4, 4), (4, 6))] \
        == [False, False, True, True, False, True]

    N = 4
    w = (-1j)**2*cyclic_sum(tensor(np.eye(N), epsilon(N)))
    moment = sum(np.conj(w[i, i, 0, 1, 2, 3]) for i in range(N))
    assert np.isclose(moment, -2)
    print('N = 4: E((x1^2+...+x4^2) x1 x2 x3 x4) = -2 lambda')
