"""An exact two-decision filter on a nearly balanced prefix.
See docs/terminal842.md. This is a local necessary condition for a particular
four-lift failure, not a competitive guarantee on its own.
"""
from fractions import Fraction as F
from itertools import combinations, product
from dataclasses import dataclass

@dataclass(frozen=True)
class Line:
    c: F
    k: F=F(0)
    def __add__(self,s):
        if isinstance(s,Line):return Line(self.c+s.c,self.k+s.k)
        return Line(self.c+s,self.k)
    __radd__=__add__
    def __neg__(self):return Line(-self.c,-self.k)
    def __sub__(self,s):return self+(-s)
    def __rsub__(self,s):return (-self)+s
    def __mul__(self,x):return Line(self.c*x,self.k*x)
    __rmul__=__mul__
    def at(self,y):return self.c+self.k*y

def interval(lines,lo,hi):
    for a in lines:
        if a.k>0:lo=max(lo,-a.c/a.k)
        elif a.k<0:hi=min(hi,-a.c/a.k)
        elif a.c<0:return
        if lo>hi:return
    if lo<=hi:return lo,hi

def coalesce(parts):
    out=[]
    for a,b in sorted(parts):
        if out and a<=out[-1][1]:
            out[-1]=out[-1][0],max(b,out[-1][1])
        else:out.append((a,b))
    return tuple(out)

def intersect(left,right):
    return coalesce((max(a,c),min(b,d)) for a,b in left for c,d in right if max(a,c)<=min(b,d))

def items(top):
    a=sorted(map(F,top),reverse=True)[:8]
    a.extend([F(0)]*(8-len(a)))
    return a[3],a[2],a[6]+a[7],a[7]

def parts(q,t,h,j,k,total,x,z,Q,lo,hi):
    R=1+q
    y=Line(F(0),F(1))
    M=Line(t+h)
    for first in range(2):
        mu,other=(M,y+j) if first else (y+j,M)
        r=mu-k
        S=total+t+y+r
        shared=[other-mu,(9+q)*mu-4*q*S]
        pieces=[(Line(t),y),(Line(t),r),(y,r)]
        for u,v in pieces:
            short=mu-q*(u+v)
            if not interval(shared+[short],lo,hi):continue
            for i,l in [(x,z),(z,x)]:
                fixed=shared+[short,3*mu-q*S-(3-q)*i]
                for tiny in (Line(t),y,r):
                    L=tiny+l+Q
                    bounds=interval(fixed+[(3+q)*mu-q*(S+R*L),mu-i-q*L],lo,hi)
                    if bounds:yield bounds

class Forecast:
    def __init__(self,before,top,t,q=F('.73284')):
        a=tuple(sorted(map(F,before)))
        assert len(a)==4 and min(a)>0 and F('.7328')<=q<F('.733')
        self.total=sum(a);self.t=F(t);self.q=F(q)
        self.x,self.z,self.Q,self.small=items(top)
        self.loads=a
        self.options=[self.pair(i) for i in range(3)]
        self.common=[intersect(left,right) for left,right in self.options]
    def pair(self,i):
        h=self.loads[i];u,v,w=self.loads[:i]+self.loads[i+1:]
        lo=3*self.total/10;hi=min(4*self.total/5,self.t+h-u)
        return tuple(coalesce(parts(self.q,self.t,h,j,k,self.total,self.x,self.z,self.Q,lo,hi))
                     for j,k in [(u,v),(v,u)])
    def first(self):
        return next((i for i,o in enumerate(self.common) if not o),1)
    def clip(self,i,y):
        h=self.loads[i];u=self.loads[int(i==0)]
        return min(F(y),self.t+h-u)
    def second(self,i,y):
        clipped=self.clip(i,y)
        return next((j for j,o in enumerate(self.options[i]) if not any(a<=clipped<=b for a,b in o)),0)
