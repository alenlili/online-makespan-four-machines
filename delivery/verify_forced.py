"""A compulsory action on one finite prefix, NOT a lower bound for the full game.
All positions in groups of four start at 0. Internal labels can be
matched to any real machine permutation when the preceding history is tied.
"""
from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from hashlib import sha256
import json
import sys

R=F(1732846501,1000000000)
def require(ok,msg):
    if not ok:raise ValueError(msg)

def verify(filename):
    raw=Path(filename).read_bytes()
    data=json.loads(raw)
    rounds=data['rounds']
    branches=data['branches']
    require(len(rounds)==19 and isinstance(branches,dict),'shape')
    seen=set()
    counts=Counter()
    values=[]
    def record(jobs,loads,packing,edge):
        require(type(packing)==str and len(packing)==len(jobs),'witness length')
        costs=[0,0,0,0]
        for machine,job in zip(packing,jobs,strict=True):
            require(machine in '0123','machine label')
            costs[int(machine)]+=job
        require(sum(costs)==sum(loads)==sum(jobs),'volume')
        high,cap=max(loads),max(costs)
        require(high*R.denominator>=cap*R.numerator,('stop',edge,high,cap))
        values.append((F(high,cap),len(jobs),edge))
        counts[len(jobs)]+=1
    def lookup(name):
        require(name not in seen and name in branches,('missing or repeated key',name))
        seen.add(name)
        length,packing=branches[name]
        require(type(length)==int and length>0,'job length')
        return length,packing
    def add(bins,i,p):
        v=bins.copy()
        v[i]+=p
        return v
    def descend(prefix,bins,key):
        p,sol=lookup(key)
        jobs=prefix+[p]
        for i in range(4):
            nxt=add(bins,i,p)
            if len(key)==8 or str(i) in key[len(key)//4*4:]:
                record(jobs,nxt,sol,('late',key,i))
            else:
                descend(jobs,nxt,key+str(i))
    prefix=[]
    bins=[0,0,0,0]
    for g,p in enumerate(rounds):
        require(type(p)==int and p>0,'initial job')
        require(len(set(bins))==1,'round boundary')
        # A fresh relabelling of the four equal loads after each round.
        for i in range(4):
            prefix.append(p)
            for k in range(i):
                record(prefix,add(bins,k,p),'0123'*g+'0123'[:i+1],('round',g,i,k))
            bins=add(bins,i,p)
    start=bins[0]
    ys=[]
    for j in range(4):
        p,sol=lookup('y'+str(j))
        ys.append(p)
        prefix.append(p)
        if j<3:
            for k in range(j):record(prefix,add(bins,k,p),sol,('Y',j,k))
        else:
            require(sol is None,'free choices must be marked explicitly')
            escapes=[add(bins,k,p) for k in range(3)]
        bins=add(bins,j,p)
    require(len(set(ys[:3]))==1 and ys[3]>ys[0],'Y sizes')
    require(len(prefix)==80,'decision depth')
    descend(prefix,bins,'')
    require(seen==set(branches) and len(seen)==1605,'reachability')
    require(max(counts)==89 and counts[89]==4*576,'terminal coverage')
    v=min(x[0] for x in values)
    require(v>=R>F(866423,500000),'threshold comparison')
    print('SHA256',sha256(raw).hexdigest())
    print('rounds',rounds,'load',start,'Y',ys)
    print('keys',len(seen),'checked stops',len(values),'depth',max(counts))
    print('min ratio',v,'~',float(v),'number of minima',sum(x[0]==v for x in values))
    print('min example',min(values))
    # Check a lower bound for OPT on the three uncovered responses.
    # At capacity C all Y are separate, then each bin has exactly one Z.
    # Two U jobs share a bin or the longest Y job also receives one U.
    high=max(max(s) for s in escapes)
    a=ys[0]
    Z,U=rounds[-1],rounds[-2]
    lower=min(2*a,a+2*Z,a+Z+2*U,ys[3]+Z+U)
    require(high*R.denominator<lower*R.numerator,'the escape does not evade immediate stopping')
    print('uncovered at job 80: 3 choices','online',high,'OPT at least',lower,'ratio at most',F(high,lower))
    top11=sorted(prefix,reverse=True)[:11]
    require(top11==[ys[3]]+[a]*3+[Z]*4+[U]*3,'eleven largest')
    mean=F(sum(prefix),4)
    require(max(ys[3]+Z,a+Z+U)==193817866518<mean==199788993884,'B_11')
    require(F(high,mean)>F('1.7329056')>R,'eleven-job gap')
    print('B11',mean,'online/B11',F(high,mean),'B12 >=',lower)
    print('PASS: a ratio at most 1.732846 requires repeating a machine at job 80')
    return v

if __name__=='__main__':
    verify(sys.argv[1] if len(sys.argv)>1 else Path(__file__).with_name('forced.json'))
