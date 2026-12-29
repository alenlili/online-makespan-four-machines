"""Homogeneous inequalities for one normalized path. Ray test uses integer determinants."""
from itertools import permutations,combinations
from math import gcd
from functools import lru_cache
from pathlib import Path
import json
from fractions import Fraction as F

archive=Path(__file__).resolve().parents[1]/'lib/joint71/height_faces.json'
def dot(x,y):
    return sum(i*j for i,j in zip(x,y,strict=True))
def sub(x,y):
    return tuple(i-j for i,j in zip(x,y,strict=True))
def det(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
           -a[1]*(b[0]*c[2]-b[2]*c[0])
           +a[2]*(b[0]*c[1]-b[1]*c[0]))
def cross(c):
    return tuple((-1)**k*det(*(r[:k]+r[k+1:] for r in c))for k in range(4))
def unit(k):
    return tuple(int(i==k) for i in range(4))
def rays(planes):
    for triple in combinations(planes,3):
        h=cross(triple)
        g=gcd(*h)
        if not g:continue
        for d in (g,-g):
            p=tuple(i//d for i in h)
            if all(dot(r,p)>=0 for r in planes):yield p

@lru_cache(None)
def points(i,j):
    # Input cone coordinates (B=b-a, C-B, J-V, S-J).
    assert i!=j and i in range(3)and j in range(3)
    base=[unit(k)for k in range(4)]
    pos=[(0,)*4,base[2],(0,0,1,1)]
    hs=[(0,)*4,base[0],(1,1,0,0)]
    out=set()
    for order in permutations(range(3)):
        if order[2]==2:continue
        raw=[sub(hs[r],pos[k])for k,r in zip((i,j,3-i-j),order)]
        for v,w,t in permutations(raw):
            for ray in rays(base+[sub(w,v),sub(t,w)]):
                out.add((*ray,dot(ray,hs[order[0]]),dot(ray,hs[order[1]]),
                        dot(ray,v),dot(ray,v)+dot(ray,w)))
    return tuple(sorted(out))

def verify(table):
    assert set(table)=={str(i)+str(j)for i,j in permutations(range(3),2)}
    for tag,faces in table.items():
        u=points(*map(int,tag))
        assert len(u)>=8 and faces
        for row in faces:
            assert len(row)==8 and all(type(k)is int for k in row)and gcd(*row)==1
            assert all(dot(row,x)>=0 for x in u)
def construct():
    import numpy as np
    from scipy.spatial import ConvexHull
    def generate(i,j):
        pp=points(i,j)
        arr=np.array(pp,dtype=float)
        arr=arr/arr[:,:4].sum(axis=1)[:,None]
        hull=ConvexHull(arr[:,1:])
        out=set()
        for w in hull.equations:
            # QHull returns an upper inequality, with the constant in w[-1].
            v=-np.concatenate(([0],w[:-1]))
            v[:4]-=w[-1]
            v=v/min(abs(v[abs(v)>1.e-6]))
            for k in range(1,65):
                row=tuple(map(round,v*k))
                if all(dot(row,x)>=0 for x in pp)and sum(dot(row,x)==0 for x in pp)>=7:
                    out.add(row);break
            else:raise ArithmeticError((i,j,v))
        print(str(i)+str(j),len(pp),len(out),flush=True)
        return sorted(out)
    data={str(i)+str(j):generate(i,j)for i,j in permutations(range(3),2)}
    verify(data)
    with archive.open('x')as f:json.dump(data,f,separators=(',',':'))

@lru_cache(None)
def read():
    data=json.loads(archive.read_bytes())
    verify(data)
    return data
def attach(m,p):
    v,j,s=[p.at(m,'W'+k)for k in '123']
    t=p.at(m,'y1')
    before=len(m.rows)
    for tag,faces in read().items():
        i,k=map(int,tag)
        a,b,c,Y,Q=[p.at(m,tag+'/'+n)for n in ('a','b','c','Y','Q')]
        h=[v,j,s]
        coords=[b-a,c-b,j-v,s-j,t+h[i]-a,p.at(m,'y2'+tag[0])+h[k]-a,Y-a+v,Q-2*a+2*v]
        for row in faces:
            f=p.total(n*q for n,q in zip(row,coords,strict=True)if n)
            if f not in m.rows:m.ge(f)
    return len(m.rows)-before
if __name__=='__main__':
    import sys
    if not __debug__:raise RuntimeError('assertions required')
    if sys.argv[1:]==['create']:construct()
    else:
        for tag,faces in read().items():
            print(tag,len(points(*map(int,tag))),len(faces))
