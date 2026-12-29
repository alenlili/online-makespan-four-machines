"""Reconstruct integer positive dependencies on almost cancelling supports."""
from fractions import Fraction as F
from math import lcm,gcd
def sumrows(rows,parts):
    d={}
    for r,w in parts:
        for i,k in rows[r].items():
            d[i]=d.get(i,0)+w*k
    return d
def margin(d):
    return -d.get(0,0)-sum(max(0,100*x) for i,x in d.items() if i)
def find_cut(rows,parts,debug=False):
    obs=sumrows(rows,parts)
    if margin(obs)>0:return parts
    if debug:print('repair',len(parts),min(w for r,w in parts),[(i,round(float(v),6)) for i,v in obs.items() if v],flush=True)
    bycol={}
    n=len(parts)
    for j,(r,w) in enumerate(parts):
        for i,v in rows[r].items():
            if i and v:bycol.setdefault(i,{})[j]=F(v)
    pivots={}
    for i in sorted(bycol,key=lambda k:abs(obs[k])):
        v=bycol[i]
        while v:
            j=min(v)
            if j not in pivots:
                pivots[j]={k:x/v[j] for k,x in v.items()}
                break
            b=v[j]
            for k,x in pivots[j].items():
                v[k]=v.get(k,0)-x*b
                if not v[k]:v.pop(k)
        if len(pivots)==n-1:break
    sol={}
    for k in reversed(range(n)):
        if k not in pivots:sol[k]=F(parts[k][1])
        else:sol[k]=-sum(x*sol[j] for j,x in pivots[k].items() if j!=k)
    if min(sol.values())<0:
        sol={i:max(0,x) for i,x in sol.items()}
    l=lcm(*(x.denominator for x in sol.values()))
    h=gcd(*(int(l*x) for x in sol.values()))
    res=[(r,int(l*sol[j])//h) for j,(r,w) in enumerate(parts) if sol[j]]
    if not margin(sumrows(rows,res))>0:
        if len(parts)>2 and min(w for _,w in parts)*10**7<max(w for _,w in parts):
            drop=min(parts,key=lambda item:item[1]);return find_cut(rows,[w for w in parts if w!=drop],debug)
        raise ArithmeticError('invalid repair')
    return res
def precise(m,t,debug=False):
    rows=m.enumerate_rows()[0];n=0
    def visit(x):
        nonlocal n
        if x[0]=='cut':
            prev=x[1]
            nxt=find_cut(rows,prev,debug)
            if prev is not nxt:
                x[1]=nxt;n+=1
        else:
            for z in x[1]:visit(z)
    visit(t)
    return n
