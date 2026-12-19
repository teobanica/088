"""Exact comparisons of the three frame bounds for the higher series."""
def above(weights, s):
    # Squared weights of the path. A zero proper leading minor is
    # followed by a negative one, since every edge weight is positive.
    a, b = 1, s
    for w in weights:
        a, b = b, s*b-w*a
        if b < 0:
            return True
    return False

def bounds(N,h):
    side = [N-1]*(h//2)
    weights = (side+[1]+side) if h%2 else ([N]+side[1:])
    count = max([2]+[s for s in range(1,N) if above(weights+[1],s)])
    short = max([1]+[s for s in range(1,N) if 2*N>s*(s+1)
                     or h>=4 and 6*N*(N-1)>s*s*(s*s-1)])
    return count,short,min(h//2,N-1)

if __name__ == '__main__':
    levels = [2,4,6,7,8,10,12]
    print('Tree counts / short walks / elimination')
    print('N  ', *['%5d'%h for h in levels])
    for n in (4,6,10,17):
        print('%2d '%n,*['%d/%d/%d'%bounds(n,h) for h in levels])
