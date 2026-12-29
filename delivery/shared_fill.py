"""Common refinement for simultaneous integral three- and four-machine packings."""
from fractions import Fraction as F
class Builder:
    def __init__(self,A,old,word,closed=False):
        self.old=old
        self.closed=closed
        self.mass=sum(A)-sum(old)
        assert self.mass>=0
        self.cuts={F(0),self.mass}
        self.online=self.split(A,word,False)
        self.data=[]
    def split(self,caps,word,scale=True):
        rest=list(caps)
        for x,k in zip(self.old,word,strict=True):rest[int(k)]-=x
        if not scale:
            assert min(rest)>=0 and sum(rest)==self.mass
        else:
            if self.closed:assert min(rest)>=0 and sum(rest)>=self.mass
            else:assert min(rest)>0 and sum(rest)>self.mass
            if sum(rest)>0:rest=[v*self.mass/sum(rest)for v in rest]
        steps=[sum(rest[:i])for i in range(1,len(rest))]
        self.cuts.update(steps)
        return word,steps
    def add(self,m,q,P,e,solo,w,v):
        p4=[(m+e)/(1+q)-p for p in list(P)+[e]]
        u=P[solo]
        p3=[m/q-(sum(P)-u),m/q-u,m/q-e]
        self.data.append((m,q,P,e,solo,self.split(p4,w),self.split(p3,v)))
    def finish(self,t,Y,maxpart=None):
        cuts=sorted(self.cuts)
        if maxpart is not None:
            parts={F(0),self.mass}
            for x,y in zip(cuts,cuts[1:]):
                n=-((x-y)//maxpart)
                parts.update(x+(y-x)*j/n for j in range(n))
            cuts=sorted(parts)
        def expand(state):
            w,br=state
            return w+''.join(str(sum(b<=c for b in br)) for c in cuts[:-1])
        J=list(self.old)+[b-a for a,b in zip(cuts,cuts[1:])]
        assert min(J)>0
        V=[]
        for m,q,P,e,solo,w,v in self.data:
            w=expand(w);v=expand(v)
            p=P[solo]
            B=[sum(P)-p,p,e]
            for g,k in zip(J,v,strict=True):B[int(k)]+=g
            z=max(B)
            if self.closed:assert q*z<=m
            else:assert q*z<m
            V.append((P[2],e,z,w,v,solo))
        return J,expand(self.online),[t,Y,V]
