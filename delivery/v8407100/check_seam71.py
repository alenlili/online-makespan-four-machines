"""Exact comparison of the assembled online rule and the full mk55e witness."""
import test_general71 as t
from fractions import Fraction as F
from decimal import Decimal,localcontext
from collections import Counter
from pathlib import Path
import json,gzip
o=t.o
lo=t.lower
def run():
    raw=lo.file.read_bytes()
    assert lo.sha256(raw).hexdigest()==lo.digest
    _,front,_=json.loads(gzip.decompress(raw))
    a=o.Scheduler();b=o.Scheduler()
    scale=F(173,97)
    seq=[]
    freq=Counter()
    state=0
    while state>=0:
        x,word,L,edges=front[str(state)]
        seq.append(x)
        before=list(a.loads)
        assert sorted(L)==sorted(before)
        k=a.push(x)
        assert b.push(scale*x)==k and b.branch==a.branch
        assert b.loads==[scale*u for u in a.loads]
        freq[a.branch]+=1
        B=max(F(sum(seq),4),o.rules.opt4(sorted(seq,reverse=True)[:12]))
        assert max(a.loads)<=o.bound*B
        state=edges[L.index(before[k])]
    cap=max(sum(x for x,v in zip(seq,word,strict=True)if v==u)for u in '0123')
    assert lo.target*cap<=max(a.loads)<=o.bound*cap
    print('mk55e scaled and unscaled',len(seq),max(a.loads),cap,dict(freq))
    d=10**8;p=73284071
    seq=[d-p]*4+[p]*4
    a=o.Scheduler()
    answer=[a.push(x) for x in seq]
    assert answer==[2,3,0,1,1,0,2,0]
    assert max(a.loads)==d+p and sum(seq)==4*d
    print('tight input',seq,'reply',answer,'loads',[int(x)for x in a.loads])
    gap=o.bound-lo.target
    assert gap==F(222288363056336422921,102499168780433435100000000)
    assert F(1732840719999,10**12)-o.bound==F(9999,10**12)
    with localcontext()as ctx:
        ctx.prec=46
        print('gap',gap,Decimal(gap.numerator)/gap.denominator)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    run()
