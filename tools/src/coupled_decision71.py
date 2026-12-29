"""Exact decisions with a shared Y1 and with actual Y2 in the middle branch."""
from dataclasses import dataclass
from fractions import Fraction as F
from interval71 import parts,choose_first,choose_second,allows,shared

@dataclass(frozen=True)
class Window:
    first:int
    degree:F
    v:F
    obs:tuple
    paths:dict

def first(obs,x,regions=None):
    v,j,s,t,z0,z1,u=map(F,obs)
    data=(v,j,s,t,z0,z1,u)
    assert 0<v<=j<=s<=t and F('.80')*v<=z0<=z1<=F('.92')*v
    assert F('.116')*v<=u<=F('.39')*v
    if regions is None:regions=parts(data)
    T=F(x)/v
    i=choose_first(regions,T)
    return (1 if i is None else i),Window(1 if i is None else i,T,v,data,regions)

def second(window,y):
    v,j,s=window.obs[:3]
    t=window.degree
    i=window.first
    r=F(y)/v
    ans=choose_second(window.paths,i,t,r)
    if ans is None:
        assert i==1 and any(a<=t<=b for a,b in shared(window.paths))
        ans=2 if v<s and v+s+2*y>2*(j+v*t) else 0
    assert ans!=i and ans in (0,1,2)
    return int(ans>min(k for k in range(3)if k!=i))

def check(obs,lengths):
    obs=tuple(map(F,obs))
    regions=parts(obs)
    v,j,s=obs[:3]
    direct=escaped=0
    for x,y in lengths:
        i,w=first(obs,x,regions)
        j2=[a for a in range(3) if a!=i][second(w,y)]
        if allows(regions[i][1][j2],x/v,y/v):
            assert i==1 and all(allows(polys,x/v,y/v)for polys in regions[i][1].values())
            assert j2==(2 if v<s and v+s+2*y>2*(j+x)else 0)
            assert all(any(a<=x/v<=b for a,b in B[0])for B in regions.values())
            escaped+=1
        else:direct+=1
    print('eliminated',direct,'middle both possible',escaped,flush=True)
    return direct,escaped

if __name__=='__main__':
    from itertools import product
    t=F('2.34')
    data=(1,1,1,1,'.8','.8','.116')
    seq=list(product([F('1.9'),t,F('3.1')],repeat=2))
    assert check(data,seq)==(8,1)
    v=1000000
    data=[v,v+200,v+510,v+600,842000,848000,165000]
    seq=list(product([2338000,2340000,2342000,2344000],repeat=2))
    check(data,seq)
