"""All common supports from rational event vertices, without numerical hull calls."""
import event_hull71 as eh
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import gcd
import sys,json
file=eh.archive.with_name('event_full.json')
def normals(pts):
    # Cache 3 x 3 minors when many tetrahedra share the same initial triple.
    found=set()
    for i,j,k in combinations(range(len(pts)-1),3):
        triple=[pts[e]for e in (i,j,k)]
        minors=[eh.cross([u[:s]+u[s+1:]for u in triple])for s in range(5)]
        for w in pts[k+1:]:
            a=[(-1)**s*eh.dot(w[:s]+w[s+1:],v)for s,v in enumerate(minors)]
            g=gcd(*a)
            if not g:continue
            r=tuple(v//g for v in a)
            if r in found:continue
            lo=hi=0
            for v in pts:
                y=eh.dot(r,v)
                lo=min(y,lo)
                hi=max(y,hi)
                if lo<0<hi:break
            else:
                assert lo<hi
                if lo<0:r=tuple(-z for z in r)
                found.add(r)
    return found
def make(p):
    parts=eh.corners(p)
    pts=sorted(set().union(*parts))
    support=normals(pts)
    fixed=set.intersection(*map(set,eh.forms(p)))
    assert len(support)==13 and len(support-fixed)==10
    rows=[]
    for r in sorted(support-fixed):
        assert r[-1]<0
        row=[-(-k*10**13//(-r[-1]))for k in r]
        assert all(k*(-r[-1])>=v*10**13 for k,v in zip(row,r,strict=True))
        rows.append(row)
    eh.validate(p,rows)
    print('vertices',len(pts),'facets',len(support),'non-basic',len(rows))
    return rows
@lru_cache(None)
def get(p):
    rows=json.loads(file.read_bytes())
    eh.validate(p,rows)
    return rows
def attach(m,p,tags,end):
    old=len(m.rows)
    for tag in tags:
        v=[p.at(m,tag+i)for i in ('a','b','c',end,'Q')]
        for face in get(p):
            f=p.total(F(w,10**13)*z for w,z in zip(face,v,strict=True)if w)
            if f not in m.rows:m.ge(f)
    return len(m.rows)-old
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    from ordinary71 import rank,enable_slim
    enable_slim()
    p=rank.p
    if sys.argv[1:]==['create']:
        rows=make(p)
        with file.open('x')as f:json.dump(rows,f,separators=(',',':'))
    elif sys.argv[1:]==['complete']:assert make(p)==get(p)
    else:print('vertices and common planes',list(map(len,eh.corners(p))),len(get(p)))
