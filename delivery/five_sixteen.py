"""A sufficient, finite test for exact transfer from the top eight to sixteen.
All interval endpoints are checked on an integer scale. No LP dependencies.
"""
from itertools import combinations
from fractions import Fraction as F
from bisect import bisect_left
from math import lcm
from shared_fill import Builder
from five_eight import Eight

def subset_weights(B,start,n):
    return [(sum(B[i]for i in it),it)for it in combinations(range(start,start+4),n)]

def certify(A,B):
    """A sorted, B four ascending groups X,Y,Z,U, all integers.
    Return an online word and five covering chains of subsets. Each link
    consists of a subset of indices in B, in the order the chain uses them.
    """
    if len(A)!=4 or len(B)!=16 or A!=sorted(A):raise ValueError('dimensions')
    a,b,c,d=A
    X,Y,Z,U=[B[i:i+4]for i in (0,4,8,12)]
    if not (d>0 and all(G==sorted(G)for G in (X,Y,Z,U))
       and 72*d<=100*X[0] and 100*X[-1]<=80*d
       and 10*d<=100*Y[0] and 100*Y[-1]<=17*d
       and Y[0]>=Z[-1] and Z[0]>=U[-1] and 100000*U[0]>=614*d
       and sum(A)-sum(B)<2*U[0]):
        raise ValueError('outside length conditions')
    online=['']*16
    for j,i in enumerate(sorted(range(4),key=lambda i:X[i]+Y[3-i]+Z[i]+U[i])):
        group=[i,7-i,8+i,12+i]
        if sum(B[k]for k in group)>A[j]:raise ValueError('online packing')
        for k in group:online[k]=str(j)
    def subsets(start):
        items=range(start,16)
        return [(sum(B[j]for j in it),it)for k in range(len(items)+1)for it in combinations(items,k)]
    W=sum(B)-sum(B[:2])-sum(B[4:6])
    pz=subset_weights(B,8,2)
    whole={2,3,6,7,*range(8,16)}
    low={}
    us=subsets(12)
    for i in (2,3):
        for j in (6,7):
            for z,p in pz:
                for u,r in us:
                    lhs=B[i]+B[j]+z+u
                    indices=(i,j)+p+r
                    if lhs*2>W:
                        lhs=W-lhs
                        indices=tuple(sorted(whole.difference(indices)))
                    low[lhs]=indices
    def cover(bases,extras,lo,hi,width):
        # Endpoints scaled by 100000. Greedily extend by a strictly
        # overlapping open interval. The resulting chain is rechecked.
        weights=sorted(bases)
        ans=[]
        if width<=0:raise ValueError('nonpositive width')
        while True:
            best=-1
            for u,r in extras:
                t=bisect_left(weights,(lo-1)//100000-u+1)
                if t and weights[t-1]+u>best:
                    best=weights[t-1]+u
                    picked=bases[weights[t-1]]+r
            new=best*100000+width
            if best<0 or new<=lo:raise ValueError('gap')
            ans.append(picked)
            if new>hi:return ans
            lo=new
    cut=a*100000+7018*d
    chains=[cover(low,[(0,())],a*100000+6570*d,cut,(a+b-W)*100000+13940*d),
            cover(low,[(0,())],cut,(a+b)*50000+7018*d,(a+b-W)*100000+14036*d)]
    base={}
    tails=[(B[i]+z,(i,)+p)for i in range(4,8)for z,p in pz]+subset_weights(B,4,2)
    for x,p in subset_weights(B,0,2):
        for y,r in tails:base[x+y]=p+r
    for j,cap in enumerate((186670,185870,185060)):
        chains.append(cover(base,subsets(12+j),184580*d,cap*d,100000*(sum(A)-sum(B)-U[j])))
    return ''.join(online),chains

def check(A,B,certificate):
    """Independently re-evaluate each chain as two actual disjoint bins."""
    a,b,c,d=A
    w,chains=certificate
    if len(chains)!=5:raise ValueError('chain count')
    online=[0]*4
    for v,i in zip(B,w,strict=True):online[int(i)]+=v
    assert all(x<=y for x,y in zip(online,A))
    # Scale by 100000, including the small change at the breakpoint.
    lo=[100000*a+6570*d,100000*a+7018*d]+[184580*d]*3
    hi=[lo[1],50000*(a+b)+7018*d,186670*d,185870*d,185060*d]
    full=[100000*(a+b)+t*d for t in (13940,14036)]
    full.extend((sum(A)-sum(B[12:13+k]))*100000 for k in range(3))
    slack=None
    for i,sets in enumerate(chains):
        allowed=set([2,3,6,7,*range(8,16)])if i<2 else set(range(12))|set(range(10+i,16))
        edge=lo[i]
        for row in sets:
            left=set(row)
            assert len(row)==len(left) and left<=allowed
            v=sum(B[j]for j in left)*100000
            z=sum(B[j]for j in allowed-left)*100000
            assert v<edge<full[i]-z
            if i<2:assert v<=z
            slack=min(edge-v,full[i]-z-edge,slack if slack is not None else edge-v)
            edge=full[i]-z
        assert edge>hi[i]
        slack=min(slack,edge-hi[i])
    return slack

class Sixteen(Eight):
    def __init__(self,A,q,X,Y,Z,U):
        super().__init__(A,q,X,Y)
        assert F('.732838')<=self.q<=F('.732841')
        assert len(Z)==len(U)==4
        self.B=self.X+self.Y+sorted(map(F,Z))+sorted(map(F,U))
        den=lcm(*(a.denominator for a in self.loads+self.B))
        a,b=([int(v*den)for v in S] for S in (self.loads,self.B))
        cert=certify(a,b)
        assert check(a,b,cert)>0
        self.online,self.chains=cert
    def realize(self,t,Y,boundary=False):
        bld=Builder(self.loads,self.B,self.online,boundary)
        for i in range(3):
            for j in (0,1):
                m,P,e,solo,I,pos=self.slots(i,j,t,Y[i],boundary)
                cap=[(m+e)/(1+self.q)-p for p in P]
                u,v=sorted((b for b in range(3)if b!=pos),key=cap.__getitem__)
                a=self.loads[0]
                line=self.chains[int(cap[u]>=a+F('.07018')*self.unit)]
                other={2,3,6,7,*range(8,16)}
                def wt(r):return sum(self.B[k]for k in r)
                f=next(set(r) for r in line if wt(r)<cap[u] and wt(other-set(r))<cap[v])
                w=[str(pos)]*16
                w[I]='3'
                for k in other:w[k]=str(u if k in f else v)
                A0=m/self.q-(sum(P)-P[solo])
                count=sum(A0>sum(self.B[12:12+k])for k in (1,2))
                rem=set(range(12))|set(range(12+count,16))
                one=m/self.q-P[solo]
                two=m/self.q-e
                f=next(set(r)for r in self.chains[2+count] if wt(r)<two and wt(rem-set(r))<one)
                word=''.join('0' if k not in rem else '2' if k in f else '1' for k in range(16))
                bld.add(m,self.q,P,e,solo,''.join(w),word)
        doc=bld.finish(t,Y,maxpart=self.B[12])
        assert len(doc[0])<=51 and sorted(doc[0])[-16:]==sorted(self.B)
        return doc
