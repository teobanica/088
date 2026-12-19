"""Section 6. Check the improved elimination, with degrees 2, 4, 12, 28.

Use exact word arithmetic. The expansions in the target can be kept
small by testing the linear relation before the final quartic operation.
"""
from collections import Counter
from itertools import product

def letter(i):
    return {(i,): 1}

def add(*terms):
    out = Counter()
    for c, poly in terms:
        for w,x in poly.items():
            out[w] += c*x
    return {w:x for w,x in out.items() if x}

def mul(*factors):
    out = {(): 1}
    for p in factors:
        # All factors are homogeneous, so every cut is unique.
        out = {w+v:c*d for w,c in out.items() for v,d in p.items()}
    return out

def F(a,b):
    return add((1,mul(a,a,b,b)),(1,mul(b,b,a,a)),(-1,mul(a,b,b,a)),(-1,mul(b,a,a,b)))

def reduce_walk(w):
    stack = []
    far = 0
    for i in w:
        if stack and stack[-1]==i:
            stack.pop()
        else:
            stack.append(i)
        far=max(far,len(stack))
    return tuple(stack),far

def project(p,s):
    counts=Counter()
    for w,c in p.items():
        for v in product(*(range(s) if i==s else [i] for i in w)):
            counts[v]+=c
    return {v:c for v,c in counts.items() if c}

def check(s):
    c = [1]*s+[-1]
    w=[letter(i) for i in range(s+1)]
    for j in range(s,2,-1):
        w=[add((1,mul(x,letter(j),w[j])),(-1,mul(w[j],letter(j),x))) for x in w[:j]]
        assert all(reduce_walk(z)[0]==(i,) for i,p in enumerate(w) for z in p)
        assert not project(add(*zip(c,w)),s)
    if s==1:
        v=add((1,mul(w[0],w[0])),(-1,mul(w[1],w[1])))
    else:
        a,b,d = (add((t,p)) for t,p in zip(c,w))
        assert not project(add((1,a),(1,b),(1,d)),s)
        v=add((1,F(a,b)),(-1,F(a,d)))
    k=2 if s==1 else 4*(2**(s-1)-1)
    assert v and all(len(z)==k for z in v)
    walks=set(map(reduce_walk,v))
    assert all(not end and far<=s for end,far in walks)
    if s<=3:
        assert not project(v,s)
    print(f's={s}, degree {k}, {len(v)} return words, radius {max(far for _,far in walks)}')

if __name__ == '__main__':
    a,b=letter(0),letter(1)
    assert F(a,b)==F(a,add((-1,a),(-1,b)))
    for s in range(1,5):
        check(s)
