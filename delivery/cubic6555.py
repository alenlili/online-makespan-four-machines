"""Exact ordered arithmetic in the cubic field Q(q), standard library only."""
from fractions import Fraction as F
from functools import total_ordering
poly=(1858170543168044756,-1791587971762771802,-1013410476507477528,-2468099959491461)
low=F('.732838539917965017')
high=low+F(1,10**18)
def polynomial(x):
    return sum(v*x**i for i,v in enumerate(poly))
def isolate():
    assert polynomial(low)>0>polynomial(high) and 0<low<high<1
    assert all(x<0 for x in poly[1:])
    assert poly[3]%11 and all(polynomial(k)%11 for k in range(11))

@total_ordering
class C:
    def __init__(self,x=0,y=0,z=0):
        if isinstance(x,C):
            assert y==z==0
            self.v=x.v
        else:self.v=(F(x),F(y),F(z))
    def __add__(self,b):return C(*(a+t for a,t in zip(self.v,C(b).v)))
    __radd__=__add__
    def __neg__(self):return C(*(-a for a in self.v))
    def __sub__(self,b):return self+(-C(b))
    def __rsub__(self,b):return C(b)-self
    def __mul__(self,b):
        t=C(b).v
        v=[F(0)]*5
        for i,r in enumerate(self.v):
            for j,s in enumerate(t):v[i+j]+=r*s
        for u in (4,3):
            for k in range(3):v[k+u-3]-=v[u]*poly[k]/poly[3]
        return C(*v[:3])
    __rmul__=__mul__
    def inverse(self):
        if not any(self.v):raise ZeroDivisionError()
        cols=[(self*z).v for z in (1,C(0,1),C(0,0,1))]
        mat=[list(row)+[F(i==0)]for i,row in enumerate(zip(*cols))]
        for i in range(3):
            k=next(k for k in range(i,3)if mat[k][i])
            mat[k],mat[i]=mat[i],mat[k]
            mat[i]=[v/mat[i][i] for v in mat[i]]
            for j in range(3):
                if j!=i:mat[j]=[x-mat[j][i]*y for x,y in zip(mat[j],mat[i])]
        out=C(*(row[-1]for row in mat))
        assert self*out==1
        return out
    def __truediv__(self,b):return self*C(b).inverse()
    def __rtruediv__(self,b):return C(b)*self.inverse()
    def __eq__(self,b):return self.v==C(b).v
    def __lt__(self,b):
        a,u,v=(self-b).v
        if a==u==v==0:return False
        l,h=low,high
        while True:
            if a+max(u*l,u*h)+max(v*l*l,v*h*h)<0:return True
            if a+min(u*l,u*h)+min(v*l*l,v*h*h)>0:return False
            mid=(l+h)/2
            if polynomial(mid)>0:l=mid
            else:h=mid
    def __repr__(self):return 'C'+repr(self.v)

root=C(0,1)
if __name__=='__main__':
    isolate()
    assert poly[0]+root*(poly[1]+root*(poly[2]+root*poly[3]))==0
    assert low<root<high
