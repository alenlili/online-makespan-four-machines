"""Exact polygon clipping. Homogeneous integer vertices (denominator,x,y)."""
from math import gcd
from fractions import Fraction as F


def primitive(v):
    d=gcd(*v)
    return tuple(t//d for t in v)


def det(u,v):
    a,b,c=u
    x,y,z=v
    return b*z-c*y,c*x-a*z,a*y-b*x


def apply(row,p):
    a,b,c=row
    d,e,f=p
    return a*d+b*e+c*f


def merge(A,B,d,e):
    if d<0:
        A,B,d,e=B,A,e,d
    assert d>0 and e<0
    return primitive(tuple(d*y-e*x for x,y in zip(A,B)))


def polygon(rows):
    vs=[(1,2,2),(1,3,2),(1,3,3),(1,2,3)]
    for row in rows:
        val=[apply(row,p) for p in vs]
        if min(val)>=0:continue
        if max(val)<0:return None
        nxt=[]
        for i in range(len(vs)):
            if val[i]*val[i-1]<0:
                nxt.append(merge(vs[i-1],vs[i],val[i-1],val[i]))
            if val[i]>=0:nxt.append(vs[i])
        vs=list(dict.fromkeys(nxt))
        assert vs
    low=min(F(v[1],v[0])for v in vs)
    high=max(F(v[1],v[0])for v in vs)
    if len(vs)==1:
        h,x,y=vs[0]
        rows=((-x,h,0),(x,-h,0),(-y,0,h),(y,0,-h))
    elif all(apply(det(vs[0],vs[1]),q)==0 for q in vs):
        axis=1 if low<high else 2
        line=primitive(det(vs[0],vs[1]))
        k=min(vs,key=lambda q:F(q[axis],q[0]))
        t=max(vs,key=lambda q:F(q[axis],q[0]))
        at=[-k[axis],0,0];at[axis]=k[0]
        bt=[t[axis],0,0];bt[axis]=-t[0]
        rows=(line,tuple(-x for x in line),tuple(at),tuple(bt))
    else:
        rows=tuple(primitive(det(vs[i-1],vs[i]))for i in range(len(vs)))
        assert all(apply(u,v)>=0 for u in rows for v in vs)
    return tuple(sorted(set(rows))),(low,high)
