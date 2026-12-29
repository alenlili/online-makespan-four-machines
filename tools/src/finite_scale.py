"""Exact normalized scheduling game and its lift. Standard library, four machines.

The theorem uses theoretical state sizes. Only the tests materialize tiny games.
"""
from __future__ import annotations
from dataclasses import dataclass
from fractions import Fraction as F
from collections import deque
from functools import lru_cache
from typing import NamedTuple

@lru_cache(maxsize=4096)
def makespan(jobs):
    v={tuple([0]*4)}
    for x in jobs:
        v={tuple(sorted(a[:j]+(a[j]+x,)+a[j+1:])) for a in v for j in range(4)}
    return min(a[-1]for a in v)

class State(NamedTuple):
    loads:tuple
    top:tuple

@dataclass(frozen=True)
class Game:
    k:int
    N:int
    K:int
    @classmethod
    def standard(cls,k):
        if type(k)!=int or k<2:raise ValueError("integer k>=2 required")
        N=64*k*k+4
        return cls(k,N,16*N*k)
    @property
    def rounds(self):return 1+(2*self.N)**(self.k+4)
    def moves(self,state):return (self.N,) if state is None else range(1,self.K+1)
    def step(self,state,x,j):
        if x not in self.moves(state) or j not in range(4):raise ValueError('illegal move')
        a,h=state if state else ((0,0,0,0),())
        b=a[:j]+(a[j]+x,)+a[j+1:]
        t=tuple(sorted(h+(x,),reverse=True)[:self.k])
        denom=max(sum(b),4*makespan(t))
        score=F(4*max(b),denom)
        scale=1
        while 2*self.N*scale<=sum(b):scale*=2
        dest=State(tuple(z//scale for z in b),tuple(z//scale for z in t if z>=scale))
        assert self.N-3<=sum(dest.loads)<2*self.N
        assert sum(dest.top)<=sum(dest.loads)
        return score,dest,scale

def graph(game,limit):
    """Explicit reachable states. Abort if a caller-specified test budget is exceeded."""
    Q=deque([None]);seen={None}
    edges={}
    while Q:
        v=Q.popleft()
        edges[v]={}
        for x in game.moves(v):
            moves=tuple(game.step(v,x,j) for j in range(4))
            edges[v][x]=moves
            for _,u,_ in moves:
                if u not in seen:
                    if len(seen)>=limit:raise OverflowError('test graph state limit')
                    seen.add(u);Q.append(u)
    return edges

def safety(edges,r,strict=False):
    safe=set(edges);losing={}
    allowed=(lambda v:v<r) if strict else (lambda v:v<=r)
    while True:
        bad={}
        play={}
        for state in safe:
            for x,answers in edges[state].items():
                j=next((i for i,(score,u,_) in enumerate(answers) if allowed(score) and u in safe),None)
                if j is None:
                    bad[state]=x
                    break
                play[state,x]=j
        if not bad:return safe,play,losing
        for v,x in bad.items():losing[v]=(len(losing)+1,x)
        safe.difference_update(bad)

def solve(edges):
    scores=sorted({s for d in edges.values()for seq in d.values()for s,_,_ in seq})
    lo=-1;hi=len(scores)-1
    while hi>lo+1:
        mid=(lo+hi)//2
        if None in safety(edges,scores[mid])[0]:hi=mid
        else:lo=mid
    val=scores[hi]
    safe,play,_=safety(edges,val)
    _,_,forced=safety(edges,val,True)
    assert None in safe and None in forced
    for state in safe:
        for x,answers in edges[state].items():
            s,v,_=answers[play[state,x]]
            assert s<=val and v in safe
    for state,(rank,x)in forced.items():
        for s,v,_ in edges[state][x]:
            assert s>=val or forced[v][0]<rank
    return val,play,forced

class Realize:
    """Lift a finite ranked adversary to physical integer jobs."""
    def __init__(self,game,value,forced):
        self.game=game
        self.value=value
        self.forced=forced
        self.state=None
        self.unit=1
        self.depth=0
        self.stopped=False
    @property
    def job(self):
        if self.stopped:raise StopIteration()
        return self.unit*self.forced[self.state][1]
    def answer(self,j):
        if self.stopped:raise StopIteration()
        rank,x=self.forced[self.state]
        score,v,b=self.game.step(self.state,x,j)
        self.depth+=1
        self.stopped=score>=self.value
        assert self.stopped or self.forced[v][0]<rank
        self.state=v;self.unit*=b
        assert self.depth<=self.game.rounds
        return self.stopped

class Lift:
    """Use an exact oracle play(state,x)->machine in the finite game."""
    def __init__(self,k,play):
        self.game=Game.standard(k)
        self.play=play
        self.unit=None;self.state=None
        self.debt=[F(0)]*4
        self.actual=[F(0)]*4
        self.virtual=[F(0)]*4
        self.last=None
    def issue(self,x):
        j=self.play(self.state,x)
        val,self.state,b=self.game.step(self.state,x,j)
        self.virtual[j]+=x*self.unit
        self.last=(val,x,j,self.unit,b)
        self.unit*=b
        return j
    def push(self,p):
        if type(p) not in (int,F) or p<=0:raise ValueError('positive rational length')
        p=F(p);k=self.game.k
        if self.state is None:
            self.unit=p/self.game.N
            i=self.issue(self.game.N)
        elif p>=k*self.unit:
            self.unit=max(self.unit,p/self.game.K)
            i=self.issue(-(-p//self.unit))
        else:
            chunk=k*self.unit
            if sum(self.debt)+p>=chunk:
                j=self.issue(k)
                self.debt[j]-=chunk
            i=min(range(4),key=self.debt.__getitem__)
            self.debt[i]+=p
        self.actual[i]+=p
        return i

def constants(k):
    game=Game.standard(k)
    ratio=F(4,k*64)
    assert 4*k*F(1,game.N-3)<=ratio<=F(3,k)
    assert (1+F(4,game.N-3))*(1+F(3,k+1))<=1+F(3,k)
    unit=(4*(1+F(1,k))+F(1,8*k))/(game.N-3)
    assert unit<F(1,10*k*k)
    assert F(9,8*k)+(F(7,4)*k+1)*unit<F(27,20*k)
    assert 1-1/((1+F(3,k))*(1+F(27,20*k)))<F(87,20*k)
    assert F(7,4)*F(87,20*k)<F(8,k)
    return F(k,k+3),1+F(27,20*k)
