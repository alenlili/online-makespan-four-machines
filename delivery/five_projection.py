"""Strict rational projection for five arrivals after a balanced history.

Each component describes one first and one second machine. The two free
coordinates are the sizes t and y. The third job is fixed canonically,
the fourth is eliminated by comparing its upper and lower bounds.
"""
from dataclasses import dataclass
from fractions import Fraction as F
from itertools import combinations, product


@dataclass(frozen=True)
class Affine:
    c: F=F(0)
    t: F=F(0)
    y: F=F(0)
    def __add__(self,b):
        if not isinstance(b,Affine):b=Affine(F(b))
        return Affine(self.c+b.c,self.t+b.t,self.y+b.y)
    __radd__=__add__
    def __mul__(self,x):return Affine(self.c*x,self.t*x,self.y*x)
    __rmul__=__mul__
    def __neg__(self):return self*(-1)
    def __sub__(self,b):return self+(-b)
    def __rsub__(self,b):return b+(-self)
    def __truediv__(self,k):return self*F(1,k)
    def at(self,t,y):return self.c+self.t*t+self.y*y


def eliminate(rows):
    """Existential y with every row strictly positive."""
    above,below,flat=[],[],[]
    for w in rows:
        if not w.y:
            flat.append(w)
            continue
        v=Affine(-w.c,-w.t)/w.y
        (below if w.y>0 else above).append(v)
    return flat+[a-b for a in above for b in below]


def interval(rows,coord='t',t=F(0)):
    lo,hi=F(0),None
    for w in rows:
        k=getattr(w,coord)
        c=w.c+w.t*t
        if k>0:lo=max(lo,-c/k)
        elif k<0:
            bound=-c/k
            hi=bound if hi is None else min(hi,bound)
        elif c<=0:return None
        if hi is not None and hi<=lo:return None
    assert hi is not None
    return lo,hi


def union(open_intervals):
    ans=[]
    for l,h in sorted(open_intervals):
        if ans and l<ans[-1][1]:
            ans[-1]=(ans[-1][0],max(ans[-1][1],h))
        else:ans.append((l,h))
    return ans


def intersection(x,y):
    return union((max(a,c),min(b,d)) for a,b in x for c,d in y
                 if max(a,c)<min(b,d))


def old_packs(jobs,caps):
    """Only labelled old load vectors within the necessary per-bin caps."""
    n=len(caps)
    seen={(F(0),)*n}
    for p in sorted(jobs,reverse=True):
        seen={u[:i]+(u[i]+p,)+u[i+1:] for u in seen for i in range(n) if u[i]+p<caps[i]}
    return seen


def exact_packs(jobs,a):
    # indices of the two jobs sharing their three-machine bin
    pairs=list(combinations(range(3),2))
    c4=[a*F(x) for x in ('1.10','1.10','1.10','.81')]
    c3=[a*F(x) for x in ('.04','2.17','1.90')]
    return product(old_packs(jobs,c4),pairs,old_packs(jobs,c3))


class Five:
    def __init__(self,loads,q):
        self.loads=sorted(map(F,loads))
        self.q=F(q)
        assert len(self.loads)==4 and F('.7328')<=self.q<=F('.733')
        self.a=self.loads[0]
        assert self.a>0 and self.loads[-1]<=F('1.01')*self.a

    def core(self,i,j,which):
        """Select h in positions 0..2, j in 0..1 of the three remaining."""
        H=self.loads.copy()
        h=H.pop(i)
        b=H.pop(j)
        k=H[0]
        t=Affine(t=F(1));y=Affine(y=F(1))
        mu=(h+t) if which else (b+y)
        r=mu-k
        R=1+self.q
        S=sum(self.loads)+t+y+r
        lines=[mu-F('3.12')*self.a]
        for x in (t,y):
            lines.extend([x-2*self.a,F('2.2')*self.a-x])
        low=[(R*S-4*mu)/(4-R)]
        high=[3*mu/self.q-S]
        return lines,low,high,mu,(t,y,r)

    def rows(self,i,j,which,pack):
        """pack=(old four loads, paired new indices, old three loads).
        Old four loads in order t,y,r,e. Old three loads in order
        pair, single, e. If some jobs are omitted the result is an outer test.
        """
        P,(f,g),C=pack
        assert len(P)==4 and len(C)==3 and 0<=f<g<=2
        vals,lo,hi,mu,Z=self.core(i,j,which)
        q=self.q;R=1+q
        lo.extend(R*(p+x)-mu for p,x in zip(P,Z))
        hi.extend([(mu-R*P[3])/q,mu/q-C[2]])
        return vals+[mu/q-C[0]-Z[f]-Z[g],mu/q-C[1]-Z[3-f-g]]+[
            a-b for a in hi for b in lo]

    def fixed(self,i,j,pack):
        # Every margin is nondecreasing in mu. It suffices to impose both
        # upper bounds on mu, with no split into cases or clipped endpoints.
        return list(dict.fromkeys(self.rows(i,j,0,pack)+self.rows(i,j,1,pack)))

    def branches(self,i,j,packs):
        for pack in packs:
            rows=self.fixed(i,j,pack)
            if interval(eliminate(rows)):
                yield rows

    def project(self,source):
        """source(i,j) returns admissible systems for that ordered pair.
        Returns the shared t interval union for each first choice and for all.
        """
        result=[]
        for i in range(3):
            first=list(source(i,0))
            second=list(source(i,1))
            intervals=[]
            for left,right in product(first,second):
                cut=interval(eliminate(left+right))
                if cut:intervals.append(cut)
            result.append(union(intervals))
        return result,intersection(intersection(result[0],result[1]),result[2])

    def exact(self,jobs):
        # The scheduling hypotheses in five.md must be checked by the caller.
        assert sum(jobs)==sum(self.loads)
        options=list(exact_packs(jobs,self.a))
        return self.project(lambda i,j:self.branches(i,j,options))

    def sizes(self,i,j,t,y):
        H=self.loads.copy()
        h=H.pop(i)
        b=H.pop(j)
        mu=min(t+h,y+b)
        return mu,mu-H[0]

    def unsafe_at(self,i,j,t,y,pack):
        """Exact pointwise test, also when the two heights are equal."""
        return all(w.at(F(t),F(y))>0 for w in self.fixed(i,j,pack))
