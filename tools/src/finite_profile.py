"""Four-machine finite game with dyadic cohorts and balanced records. Python standard library."""
from __future__ import annotations
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from finite_scale import Game,State,Lift,makespan
from finite_counts import canonical,Bounds


def cube_root(k):
    n=1
    while n**3<k:n*=2
    a=n//2
    while a+1<n:
        j=(a+n)//2
        if j**3>=k:n=j
        else:a=j
    return n


def settings(k):
    if type(k)!=int or k<2:raise ValueError("k must be at least 2")
    D=k.bit_length()-1
    return cube_root(k),D,1<<D


def record_limit(k):
    m,D,W=settings(k)
    g=Game.standard(k)
    L=(g.K//W).bit_length()
    slots=640*m*m*D*L
    alphabet=1+L*(D+2)*(g.K+1)*(4*g.K+1)**2
    return slots,alphabet


def bounds(k):
    g=Game.standard(k)
    slots,alphabet=record_limit(k)
    n=1+(2*g.N)**4*alphabet**slots
    return Bounds(g.N,g.K,n,((16*k+1).bit_length()-1)*(n-2))


# A row (age, depth, left, number, total) records tasks in their issuance units.
# Integer left endpoints are strictly positive. Depth -1 denotes an exact length.
def insert(table,x,k):
    m,D,W=settings(k)
    if x<W:return table
    data={(u,d,l):(n,t)for u,d,l,n,t in table}
    if x>=m*W:
        key=0,-1,x
        n,t=data.get(key,(0,0))
    else:
        for d in range(D+1):
            width=W>>d
            key=0,d,(x//width)*width
            n,t=data.get(key,(0,0))
            if d==D or n<(1<<d)//(2*m*D):break
    data[key]=n+1,t+x
    return tuple((*i,*v) for i,v in sorted(data.items()))


def older(table,B,k):
    if B<=0 or B&(B-1):raise ValueError('unit change must be a power of two')
    W=settings(k)[2]
    inc=B.bit_length()-1
    return tuple((u+inc,d,l,n,t) for u,d,l,n,t in table if l>=W<<(u+inc))


def balanced(n,t):
    v,s=divmod(t,n)
    return (v,)*(n-s)+(v+1,)*s


def exact_jobs(table):
    return tuple(F(x,1<<u) for u,d,l,n,t in table for x in balanced(n,t))


@lru_cache(maxsize=300)
def offline(table):
    exponent=max((r[0] for r in table),default=0)
    work=tuple(sorted((x<<(exponent-u) for u,d,l,n,t in table for x in balanced(n,t)),reverse=True))
    return F(makespan(work),1<<exponent)


class ProfileGame(Game):
    @property
    def rounds(self):return bounds(self.k).moves
    def step(self,state,x,j):
        if x not in self.moves(state) or j not in range(4):raise ValueError('illegal move')
        a,h=state if state else ((0,0,0,0),())
        b=a[:j]+(a[j]+x,)+a[j+1:]
        t=insert(h,x,self.k)
        P=max(F(sum(b),4),offline(t))
        B=1
        while 2*self.N*B<=sum(b):B*=2
        new=State(tuple(y//B for y in b),older(t,B,self.k))
        assert self.N-3<=sum(new.loads)<2*self.N
        assert sum(F(r[4],1<<r[0])for r in new.top)<sum(new.loads)+4
        return F(max(b),P),new,B


class SortedProfile(ProfileGame):
    def step(self,state,x,j):
        val,dest,B=super().step(state,x,j)
        return val,canonical(dest),B


class ProfileLift(Lift):
    def __init__(self,k,play):
        super().__init__(k,play)
        self.game=ProfileGame.standard(k)


def relocate(groups):
    """Match one assignment to target jobs by decreasing squared discrepancies.
    groups contains (source_lengths, source_labels, target_lengths) for each class.
    All lengths must be integers or Fractions. The count per label per class is fixed.
    """
    delta=[0]*4
    rows=[]
    for old,labels,new in groups:
        assert len(old)==len(new)==len(labels) and sum(old)==sum(new)
        for x,i,y in zip(old,labels,new,strict=True):delta[i]+=y-x
        rows.append((tuple(new),list(labels)))
    moves=0
    while True:
        changed=False
        for new,who in rows:
            for a,x in enumerate(new):
                i=who[a]
                for b,y in enumerate(new):
                    j=who[b]
                    if 0<x-y<delta[i]-delta[j]:
                        who[a],who[b]=j,i
                        delta[i]-=x-y
                        delta[j]+=x-y
                        changed=True
                        moves+=1
                        break
                if changed:break
            if changed:break
        if not changed:break
    return tuple(delta),[p for v,p in rows],moves
