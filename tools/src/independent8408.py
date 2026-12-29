"""Independent integer replay of the sibling six-path proof, including projected rows."""
import sys,json
from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path
from hashlib import sha256
home=Path(__file__).resolve().parents[2]

def integer_rows(m):
    assert len(set(m.names))==len(m.names)
    allrows,groups=m.enumerate_rows()
    denom=1
    for r in allrows:
        for i,v in r.items():
            assert type(v) in (int,F) and type(i)==int and 0<=i<len(m.names)
            denom=lcm(denom,v.denominator)
    rows=[tuple((k,v.numerator*(denom//v.denominator)) for k,v in r.items()) for r in allrows]
    for r,g in zip(rows,allrows,strict=True):
        assert all(F(x,denom)==g[i] for i,x in r)
    return rows,groups,denom

def replay(m,proof,projection=False):
    rows,groups,den=integer_rows(m)
    count=0
    out=[]
    worst=None
    def dfs(node,used,avail):
        nonlocal count,worst
        tag,a=node
        if tag=='cut':
            count+=1
            sums=[0]*len(m.names)
            assert a
            for i,z in a:
                assert i in avail and type(i)==int and type(z)==int and z>0
                for k,t in rows[i]:sums[k]+=z*t
            d=7 if projection else 1
            sums[0]+=100*sum(max(0,x) for x in sums[d:])
            if projection:
                e=max(abs(x) for x in sums[:7])
                out.append(tuple(F(x,e) for x in sums[:7]))
            else:
                assert sums[0]<0
                worst=max(worst or sums[0],sums[0])
        else:
            assert type(tag)==int and 0<=tag<len(groups) and tag not in used
            assert len(a)==len(groups[tag])>0
            for j,t in enumerate(a):
                dfs(t,used|{tag},avail|set(groups[tag][j]))
    dfs(proof,set(),set(range(len(m.rows))))
    if projection:return out
    return count,F(-worst,den*10**15)

def domcheck(original,coarse,p):
    r=p.r
    pts=[(1,1,1,1),(1,1+r,1+r,1+r),(1,1,1+r/p.W[1],1+r/p.W[1]),(1,1,1,1+r/p.W[2])]
    vals=[(*v,*map(F,z),F(u)) for v,z,u in product(pts,[('.80','.80'),('.80','.92'),('.92','.92')],['.116','.39'])]
    def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
    estim=[[c.dot(v) for v in vals] for c in coarse]
    for item in set(original):
        factor=-1/item[6] if item[6]<F('-.01') else 1
        lower=[factor*dot(item,v) for v in vals]
        if max(lower)<0:continue
        assert any(all(a<=b for a,b in zip(lower,bounds,strict=True)) for bounds in estim)

