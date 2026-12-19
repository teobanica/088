"""Section 3. Check every possible cut in small alphabets and degrees."""
from itertools import product, permutations

def blocks(r):
    a = ('01'*r)[:r]
    b = '01' + '0'*(2*r-4) + '10'
    a += a[::-1]
    exch = str.maketrans('01','10')
    return (a, a.translate(exch), b, b.translate(exch))

def pal(s):
    return s == s[::-1]

def cuts(s,k,m):
    A,B = [],[]
    for i in range(len(s)):
        if pal(s[k:k+m]) and pal(s[k+m:]): A.append(s[:k])
        if s[k::2] == s[k+1::2]: B.append(s[:k])
        s = s[1:]+s[0]
    return A,B

def small(r):
    m = 2*r
    if r < 4:
        markers = ('0110','1001') if r == 2 else ('010010','101101')
        top = r-1
    else:
        markers = blocks(r)
        top = m+1
    count = 0
    for k in range(1,top+1):
        for letters in product('01',repeat=k):
            u = ''.join(letters)
            if k < m:
                if r < 4:
                    q,t = markers
                else:
                    q = next(a for a in markers[:2] if a[m-k-1]!=u[0])
                    t = next(a for a in markers[2:] if a[k]!=u[-1])
                assert cuts(u+q+t,k,m) == ([u],[])
            else:
                bad = 0
                for q,t in permutations(markers,2):
                    A,B = cuts(u+q+t,k,m)
                    assert not B
                    expected = [u]
                    if pal(u[:m]): expected.append(u[m:]+q)
                    if pal(u[-m:]): expected.append(t+u[:-m])
                    if sorted(A) != sorted(expected): bad += 1
                assert bad <= 2
                if k == m and pal(u): assert bad == 0
            count += 1
    if r >= 4:
        q = markers[0]
        A,B = cuts(q+'1'+'0'*(2*m),m+1,m)
        assert len(B)==2
        value = lambda w: int(pal(w[:m]) and w[-1]=='1')-int(pal(w[1:]) and w[0]=='1')
        assert sum(map(value,B)) == 1
        assert sum(map(value,A)) == 0
    print(f'r={r}: all {count} binary words of lengths 1 through {top} checked')

if __name__ == '__main__':
    for r in range(2,6): small(r)
