"""Rebuild just the new Z branches from the fixed 58-model packet."""
import sys, json, hashlib
from pathlib import Path
from fractions import Fraction as F
from independent8408 import replay,domcheck
home=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(home/'tools/lib/bend71'),str(home/'delivery/v8415')]
import verify8407100 as check
from verify8407100 import rk as rank
modes=('outside','low','high','near_low','near_high')
root=home/'tools/lib/joint71'
def checkone(mode,raw):
    assert __debug__ and mode in modes
    seed=json.loads(raw)
    assert len(seed['trees'])==len(seed['seeds'])
    saved=rank.file
    def packet(name):
        assert name=='joint_'+mode
        return seed
    try:
        rank.file=packet
        stats=[0]
        z,opts,proof,observed=rank.joint(mode,stats)
    finally:rank.file=saved
    assert all(tag in (rank.a.tags if mode=='outside' else rank.sides) for tag,t in seed['trees'])
    check.zlocal(z,mode!='outside')
    count=0
    for (model,tree,support),obs in zip(opts,observed,strict=True):
        check.ylocal(model)
        rows=replay(model,tree,True)
        count+=len(rows)
        assert set(rows)=={tuple(r.get(i,0)for i in range(7))for r in support}
        domcheck(rows,support2:=rank.a.core(support,10**12),rank.p)
        assert len(obs)==7 and len(support2)>0
    assert stats[0]==count
    n,mar=replay(z,proof)
    h=hashlib.sha256(raw).hexdigest()
    print(mode,'leaves',n,'margin',str(mar),'trees',len(opts),'projected',count,h,flush=True)
    return dict(mode=mode,sha256=h,leaves=n,margin=str(mar),trees=len(opts),projected=count)
def run():
    if not __debug__:raise RuntimeError("enable assertions")
    for arg in sys.argv[1:] or modes:
        mode,_,post=arg.partition(':')
        assert mode in modes
        fn='joint_'+mode
        out=root/(fn+'.json')
        stat=root/(fn+'.verified')
        if post:
            name=home/'tools/tmp/v8407100'/(fn+'_'+post+'.json')
            body=name.read_bytes()
            assert not out.exists() and not stat.exists()
            record=checkone(mode,body)
            root.mkdir(exist_ok=True)
            with out.open('xb')as f:f.write(body)
            with stat.open('xb')as f:f.write(json.dumps(record,indent=2).encode())
        else:
            assert checkone(mode,out.read_bytes())==json.loads(stat.read_bytes())
if __name__=='__main__':run()
