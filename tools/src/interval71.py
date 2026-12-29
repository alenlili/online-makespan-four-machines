"""Exact local six-path decision for one observed vector, by two eliminations."""
from fractions import Fraction as F
from itertools import product,permutations
from pathlib import Path
from polygon71 import polygon
from math import gcd,lcm
import sys
home=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(home/'tools/lib/bend71'),str(home/'delivery/v8415')]
import proof8407100 as p

class Empty(Exception):
    pass

def raw(row):
    den=lcm(*(x.denominator for x in row.values()))
    return tuple(int(den*row.get(i,0))for i in range(5))

def simple(rows,n):
    # columns: constant, first length, second length, third height, g.
    # 2..3 and 3..4 here use V=1.
    ans={}
    lo=[2,2,3,3][:n]
    for row in rows:
        if len(row)!=n+1:raise ValueError('dimension')
        c=row[0]
        w=row[1:]
        base=c+sum(x*y for x,y in zip(w,lo))
        if base+sum(min(0,x) for x in w)>=0:continue
        if base+sum(max(0,x) for x in w)<0:raise Empty
        k=gcd(*w)
        direction=tuple(t//k for t in w)
        old=ans.get(direction)
        if old is None or old[0]*k>c*old[1]:
            ans[direction]=(c,k,row)
    return [v[2]for v in ans.values()]

def cut(rows,n):
    a=[r for r in rows if r[-1]>0]
    b=[r for r in rows if r[-1]<0]
    rest=[r[:-1]for r in rows if not r[-1]]
    # Keep the box even if a row on its boundary was simplified away.
    floor=2 if n<=2 else 3
    a.append(tuple([-floor]+[0]*(n-1)+[1]))
    b.append(tuple([floor+1]+[0]*(n-1)+[-1]))
    def gen():
        yield from rest
        for f in a:
            for t in b:
                yield tuple(f[-1]*y-t[-1]*x for x,y in zip(f[:-1],t[:-1]))
    return simple(gen(),n-1)

def interval(rows):
    lo=F(2);hi=F(3)
    for c,k in rows:
        if k>0:lo=max(lo,F(-c,k))
        elif k<0:hi=min(hi,F(-c,k))
        elif c<0:raise Empty
        if lo>hi:raise Empty
    return lo,hi

def union(parts):
    out=[]
    for h,l in sorted(parts):
        if not out or out[-1][1]<h:out.append((h,l))
        elif out[-1][1]<l:out[-1]=(out[-1][0],l)
    return out

def intersect(left,right):
    return union((max(a,c),min(b,d)) for a,b in left for c,d in right if max(a,c)<=min(b,d))

def path(observed,i,j):
    v,J,S,T,x,z,w=observed
    assert v==1 and v<=J<=S<=T and 0<x<=z and w>=0 and i!=j
    assert J-v+p.W[1]*(S-J)+p.W[2]*(T-S)<=p.r*v
    one,t,y,h,g=[p.Row({k:F(1)})for k in range(5)]
    origins=[q*one for q in (v,J,S)]
    T=T*one
    h1=t+origins[i]
    h2=y+origins[j]
    last=h-origins[3-i-j]
    q=p.target
    result={}
    for (u,c),flip in product([(h1,h2),(h2,h1)],(False,True)):
        a,b=(h,u) if not flip else (u,h)
        basic=[c-u,b-a,c-b,F('1.0024')*a-c,g-F('1.055')*a,
               F('1.0585')*a-g,a+g-T-(1+q)/4*(a+b+c+g)]
        lengths=(t,y,last)
        for l,r,k in permutations(range(3)):
            Y=lengths[l]
            Q=Y+lengths[r]
            rows=basic+[lengths[r]-Y,lengths[k]-lengths[r]]
            fs,bare,tilt,coarse,gain=p.blocks(a,b,c,g,Q)
            rows=rows+[gain-b+a,F('.002049')*a-gain]
            try:initial=simple(map(raw,rows),4)
            except Empty:continue
            cases=[[bare,*coarse,*fs],[bare,*coarse,*[f+tilt if k0 in (1,3,6)else f for k0,f in enumerate(fs)]],
                   p.more(a,b,c,g,Q)]
            for r0,u0 in set([(x,z),(z,x)]):
                lower=[F(1,3-q)*(b+c+T),Y+(w+u0)*one]
                upper=[F(1,1+q)*(a+g-T),F(1,q)*(a-r0*one)]
                caprows=[raw(y0-x0)for x0 in lower for y0 in upper]
                for extra in cases:
                    try:
                        block=simple([*initial,*caprows,*map(raw,extra)],4)
                        poly=cut(cut(block,4),3)
                        ans=polygon(poly)
                        if ans is not None:result[ans[0]]=ans[1]
                    except Empty:pass
    return list(result.items())

def combine(A,B):
    winners=[]
    for (s,(l,r)),(t,(x,y)) in product(A,B):
        if max(l,x)>min(r,y):continue
        try:winners.append(interval(cut(s+t,2)))
        except Empty:pass
    return union(winners)

def parts(obs):
    data=tuple(F(t)/F(obs[0])for t in obs)
    answers={}
    for i in range(3):
        paths={j:path(data,i,j)for j in range(3)if j!=i}
        answers[i]=(combine(*paths.values()),paths)
    return answers

def shared(windows):
    out=[(F(2),F(3))]
    for first,_ in windows.values():
        out=intersect(out,first)
    return out

def allows(paths,u,v):
    if not 2<=u<=3 or not 2<=v<=3:return False
    return any(lo<=u<=hi and all(c+x*u+y*v>=0 for c,x,y in poly)
               for poly,(lo,hi) in paths)

def choose_first(windows,t):
    return next((i for i,(data,_) in windows.items()if not any(a<=t<=b for a,b in data)),None)

def choose_second(windows,i,t,y):
    return next((j for j,choices in windows[i][1].items()if not allows(choices,t,y)),None)
