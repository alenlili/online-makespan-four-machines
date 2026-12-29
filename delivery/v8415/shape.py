"""Exact nonnegative linear combinations for the packing step of upper.md.

A vector represents an affine expression. Its first entry is the constant.
Each member of 'rows' is assumed >= 0. The conclusion is 'goal' > 0.
The certificate lists row numbers, counting from zero. Only Python's
standard library is used. All reconstruction is over the rationals.
"""
from pathlib import Path
from fractions import Fraction as F
from itertools import combinations, permutations, product
import json
from rules import q,R,h,delta,W,tau,alpha
theta=F('.177')

class Lin(tuple):
    def __add__(self,v):return Lin(x+y for x,y in zip(self,v,strict=True))
    def __sub__(self,v):return Lin(x-y for x,y in zip(self,v,strict=True))
    def __mul__(self,s):return Lin(x*s for x in self)
    def __truediv__(self,s):return Lin(x/s for x in self)
    __rmul__=__mul__

def systems():
    O,v,f,s,w,D,p,A=(Lin(F(i==k) for i in range(8)) for k in range(8))
    P=[D-f,p,q*O-v]
    P0=[D-f,p,q*A-s]
    small=[A,f-v,s-f,w-s,D-q*O,s+p-q*O,(W+2*q)*O-D-s-p-w,s-h*O,
           D-q*A,v+p-q*A,(W+2*q)*A-D-v-p-w,s-h*A]
    pairs=list(combinations(range(3),2))
    for (a,e),(a0,e0) in product(pairs,pairs):
        rows=small+[O-P[a]-P[e],A-P0[a0]-P0[e0]]
        for k,goal in enumerate((v-F('0.23128')*O,v+theta*f-w/alpha-theta*w)):
            yield ('shape',a+1,e+1,a0+1,e0+1,k),rows,goal,[]

def combine(rows,goal,support):
    """Find coefficients matching the nonconstant part, then check the residual."""
    fixed=support[:1]==[-1]
    if fixed: support=support[1:]
    assert all(type(i)==int and 0<=i<len(rows) for i in support)
    columns=[rows[i] for i in support]
    n=len(columns)
    eq=[[v[k] for v in columns]+[goal[k]] for k in range(1,len(goal))]
    if fixed:
        eq.append([v[0] for v in columns]+[goal[0]-F(1,1000)])
    for j in range(n):
        r=next(i for i in range(j,len(eq)) if eq[i][j])
        eq[j],eq[r]=eq[r],eq[j]
        eq[j]=[x/eq[j][j] for x in eq[j]]
        for i in range(len(eq)):
            if i!=j and eq[i][j]:
                eq[i]=[x-eq[i][j]*y for x,y in zip(eq[i],eq[j])]
    coeff=[eq[i][-1] for i in range(n)]
    rem=goal
    for a,v in zip(coeff,columns,strict=True):
        assert a>=0
        rem=rem-a*v
    assert not any(rem[1:]) and rem[0]>0,rem
    return rem[0],coeff
