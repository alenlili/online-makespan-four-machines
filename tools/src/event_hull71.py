"""Common supporting planes of the two corrected Y cases and the H case."""
from fractions import Fraction as F
from itertools import combinations
from functools import lru_cache
from math import lcm,gcd
from route_hull71 import dot,cross,archive
import json,sys
file=archive.with_name('event_faces.json')
def primitive(v):
    scale=lcm(*(z.denominator for z in v))
    r=[int(z*scale)for z in v]
    k=gcd(*r)
    return tuple(x//k for x in r)
def forms(p):
    a,b,c,d,Q=[p.Row({i:1})for i in range(5)]
    lines,bare,tilt,coarse,gain=p.blocks(a,b,c,d,Q)
    basic=[b-a,c-b,F('1.0024')*a-c,d-F('1.055')*a,F('1.0585')*a-d,
           gain-b+a,F('.002049')*a-gain]
    def rows(items):
        return sorted(set(primitive([r.get(k,0)for k in range(5)])for r in basic+items))
    return [rows([bare,*coarse,*lines]),
            rows([bare,*coarse,*[x+tilt if i in (1,3,6)else x for i,x in enumerate(lines)]]),
            rows(p.more(a,b,c,d,Q))]
def normal4(cc):
    r,*rows=cc
    q=[cross([s[:k]+s[k+1:]for s in rows])for k in range(5)]
    a=[(-1)**i*dot(r[:i]+r[i+1:],v)for i,v in enumerate(q)]
    g=gcd(*a)
    if g==0:return None
    return tuple(w//g for w in a)
def vertices(rows):
    out=set()
    for quartet in combinations(rows,4):
        v=normal4(quartet)
        if not v or not v[0]:continue
        if v[0]<0:v=tuple(-r for r in v)
        if all(dot(row,v)>=0 for row in rows):out.add(v)
    return sorted(out)
@lru_cache(None)
def corners(p):
    return tuple(vertices(rows)for rows in forms(p))
def validate(p,faces):
    # The three cones have bounded a=1 sections by the B,C,D and gain bounds.
    sets=corners(p)
    assert all(sets) and faces
    for r in faces:
        assert len(r)==5 and all(type(i)is int for i in r)
        assert all(dot(r,v)>=0 for u in sets for v in u)
    return list(map(len,sets))
def create(p):
    import numpy as np
    from scipy.spatial import ConvexHull
    sets=corners(p)
    pts=sorted(set().union(*sets))
    print('corners',list(map(len,sets)),len(pts),flush=True)
    hull=ConvexHull(np.array([[k/v[0]for k in v[1:]]for v in pts]))
    fixed=set.intersection(*map(set,forms(p)))
    unique=set()
    for group in hull.simplices:
        r=normal4([pts[int(i)]for i in group])
        if not r:continue
        if any(dot(r,v)<0 for v in pts):r=tuple(-w for w in r)
        if any(dot(r,v)<0 for v in pts)or r in fixed:continue
        unique.add(r)
    out=set()
    for r in unique:
        s=abs(r[-1]) or max(map(abs,r))
        v=tuple(-(-k*10**13//s)for k in r)
        out.add(v)
    faces=sorted(out)
    validate(p,faces)
    print('faces',len(faces),flush=True)
    with file.open('x')as f:json.dump(faces,f,separators=(',',':'))

@lru_cache(None)
def get(p):
    faces=json.loads(file.read_bytes())
    validate(p,faces)
    return faces
def attach(m,p,tags,end):
    old=len(m.rows)
    for tag in tags:
        v=[p.at(m,tag+i)for i in ('a','b','c',end,'Q')]
        for face in get(p):
            s=max(map(abs,face))
            f=p.total(F(w,s)*z for w,z in zip(face,v,strict=True)if w)
            if f not in m.rows:m.ge(f)
    return len(m.rows)-old
if __name__=='__main__':
    if not __debug__:raise RuntimeError('use assertions')
    from ordinary71 import rank,enable_slim
    enable_slim()
    p=rank.p
    if sys.argv[1:]==['create']:create(p)
    else:print('corners and joint planes',list(map(len,corners(p))),len(get(p)))
