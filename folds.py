"""Section 10. Exhaustive search for marks on the two traversals of a path."""
from itertools import combinations

def obstruction(l, n):
    # Marked positions 2i and 2j+1 must not be adjacent on the circle.
    # A and B can be interchanged via a rotation. Translate A to contain 0.
    k = 2*l - 2*n - 2
    if k <= 0:
        return None
    d = l//2 + 1
    for a in range(1, k//2 + 1):
        for x in combinations(range(1, l), a-1):
            A = (0,) + x
            free = set(range(l)) - set(A) - {(i-1)%l for i in A}
            for b in range(a, min(len(free), k-a)+1):
                if a*b < l*(n-d+1):
                    continue
                for B in combinations(sorted(free), b):
                    if min(sum((t-i)%l in B for i in A) for t in range(l)) > n-d:
                        return A, B
    return None

if __name__ == '__main__':
    for m in range(1, 13):
        n=m//2+1
        for l in range(n+1,m+1):
            q=obstruction(l,n)
            if q:
                assert m == 11
                print('No separating fold for m =', m, 'at length', 2*l, 'with marks', q)
                break
        else:
            assert m != 11
            print('Separating folds for all required patterns at m =', m, 'n =', n)
    A = (0,1,2,5)
    B = (3,6,7,8)
    assert not set(B).intersection(set(A)|{(i-1)%11 for i in A})
    assert {(a+b)%11 for a in A for b in B} == set(range(11))
