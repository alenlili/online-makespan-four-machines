"""Incremental checks for the integration. Does not rebuild large tables."""
import sys,ctypes
from pathlib import Path
from fractions import Fraction as F
from itertools import product
from unittest.mock import patch
if not __debug__:raise RuntimeError('enable assertions')
project=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(project/'delivery/v8407100'))
import online8407100 as o
e=F(1,2**89)
def gates():
    modes=set();cnt=0
    H=F(1)
    for m,gap,gg,bump in product([F(s)+d for s in ('.135','.145')for d in (-e,0,e)],
          [s+d for s in (o.rk.floor,o.rk.fence,o.rk.roof) for d in (-e,0,e)],
          [F('1.054')+d for d in (-e,0,e)]+[F('1.11')],(-e,0,e)):
        b=m;c=m*(1+gap);g=gg*m
        sw=o.rk.switch((m,b,c,g),H-c)
        assert sw==(F('.135')<=m<=F('.145') and o.rk.floor<=gap<=o.rk.roof)
        Q=F('1.72')*m-m-g+o.bound*(m+b+c+g)/4+bump
        mode=o.table.select(sw,H-(c-b if sw else 0),m,b,c,g,Q)
        if sw:
            assert mode==('high' if gg>F('1.054') else 'near_low' if gap<o.rk.fence else 'low')
        elif bump>=0:assert mode=='roof'
        elif mode=='o0':assert m<=F('.135')
        elif mode=='o1':assert m>=F('.145')
        elif mode=='o3':assert gap<=o.rk.floor
        else:assert mode=='o4' and gap>=o.rk.roof
        modes.add(mode);cnt+=1
    assert modes==set(o.table.cases)
    print('switch checks',cnt,sorted(modes))
def mixed():
    tests=0
    for jb in (False,True):
        vals=(F(1),F('.14'),F('.14'),F('.14001')if jb else F('.14'),F('.147'),F('.196'),F('.86'))
        if jb:models=o.extra_mixed()
        else:
            # Only bypass the pure slot, leaving all seven loaded mixed pairs unchanged.
            with patch.object(o.table,'decision',lambda x:None):
                models=o.competing('o1')[1:]
            o.competing.cache_clear()
        assert len(models)==(15 if jb else 7)
        for mask,(z,tree) in enumerate(models,1):
            for i,t in enumerate(('00/','01/','20/','21/')[:4 if jb else 3]):
                assert (t+'tilt' in z.tags)==(not(mask>>i&1))
            fixed=dict(zip(z.names[:7],vals,strict=True))
            side=lambda n:int(n.startswith('2'))
            k,node=o.decide(z,tree,fixed,side)
            m,r=o.restrict(z,tree,fixed,side)
            assert k==m and node==r
            if not k or jb:
                tag=str(2*k)
                more=fixed|{tag+'/E':e,tag+'/F':0,tag+'/z':F('.86')}
                nextside=lambda n:int(n.startswith(tag+'1/'))
                assert o.decide(z,node,more,nextside)==o.restrict(z,r,more,nextside)
                tests+=1
    print('22 mixed first decisions and',tests,'second decisions identical to rational restrict')
class Model:
    names=list('HabcgQy')
def logic():
    # Exhaust every Boolean outcome of the per-cell impossibility oracle.
    z=Model()
    seq=[(z,i)for i in range(16)]
    s=o.Scheduler()
    v=(1,1,1,1)
    def mock(m,idx,known,side):
        return (bits>>idx)&1,idx
    with patch.object(o,'possible',lambda *args:True),patch.object(o.table,'select',lambda *args:'x'),patch.object(o.table,'decision',lambda mode:seq[0]),patch.object(o,'extra_mixed',lambda:seq[1:]),patch.object(o,'competing',lambda mode:seq[:8]),patch.object(o,'decide',mock):
        for jb in [False,True]:
            n=4 if jb else 2
            for bits in range(1<<(4*n)):
                k,proofs=o.switched_second(7,v,1,1,6) if jb else s.zsecond(7,v,1,1,6,6)
                assert k in (0,2)
                if k==0:
                    chosen=proofs[2]if jb else proofs
                    ids=[t for _,_,t in chosen]
                    assert [i%4 for i in ids]==list(range(4)) and len({i//4 for i in ids})==1
                    assert all(not(bits>>i&1)for i in ids)
                else:
                    assert all((bits>>(4*i))&15 for i in range(n))
                    if jb:
                        ids=[t for _,_,t in proofs[2]]
                        assert [i//4 for i in ids]==list(range(4)) and all(bits>>i&1 for i in ids)
                    else:assert not proofs
        group=[(z,{},i)for i in range(4)]
        for bits in range(16):
            for info in [group,('both',0,group),('both',2,group)]:
                j=s.zthird(7,7,info,1,1,7,8,6)
                assert all(any((bits>>(u+2*v)&1)==j for other in (0,1)
                    for u,v in ([(a,other)]if j==0 else [(other,a)])) for a in (0,1))
    print('logic only: 65536+256 Z2 grids and 48 Z3 tables')
def live():
    def state(seq):
        s=o.Scheduler()
        for x in seq:s.push(x)
        return s
    start=[1000,1008,1000,1000]
    for x,tag,flag,nexttag in [(2180,'Jstar',4,'Nstar'),(2340,'Y1',5,'Y2')]:
        for d in (-e,0,e):
            s=state(start+[x])
            assert s.branch==tag,(tag,s.branch,s.loads)
            hi=s.loads.index(max(s.loads))
            old=s.saved[hi]
            assert s.flags[hi]==flag
            for _ in range(96):
                s.push(F(1,96))
                assert s.branch=='S' and s.saved[hi] is old
            H=s.loads[hi]
            i=s.push(F('.65')*H+d)
            assert s.branch==(nexttag if d>0 else 'L')
            if d>0:assert s.flags[i]==1 and s.saved[i] is None
            assert s.flags[hi]==flag and s.saved[hi] is old
    # Conditional start, testing the actual caller, old-rank lookup, S survival and return to Y2.
    s=o.Scheduler()
    s.loads=[F(1)]*4
    s.big=list(map(F,['.85','.84','.8','.8','.1','.1','.058','.058']))
    hi=s.push(F('2.34'))
    w=s.saved[hi]
    assert s.branch=='Y1' and isinstance(w,o.coupled.Window) and w.first==1
    assert w.obs[4:]==(F('.8'),F('.8'),F('.116'))
    for _ in range(17):
        s.push(e)
        assert s.branch=='S' and s.saved[hi] is w
    j=s.push(F('2.34'))
    assert s.branch=='Y2' and s.flags[j]==1 and j==0
    print('from empty J*/N*, Y1/Y2; synthetic Window + 17 S + Y2')
def integrated():
    # Real ascending ranks, genuine mixed certificate lookup, no patched call.
    for gap,tag in [(0,'roof'),(5,'high')]:
        log=[]
        H=7170000
        s=o.Scheduler()
        for x in [1000000,1054000,1000000,1000000+gap,6170000,50,50,H-1000000-5000]:
            s.push(x)
            log.append(s.branch)
        assert log[4:]==[('JB' if gap else 'J3'),'S','S','Z2'],log
        _,h,j,info=s.stage
        assert h==H and info is not None
        assert o.table.select(bool(gap),h,1000000,1000000,1000000+gap,1054100,2000000)==tag
        if gap:assert info
        for val in (30,70,6130000):
            s.push(val)
            log.append(s.branch)
        assert log[-3:]==['AH','AH','Z3']
        print('integrated',tag,'Z2 heights',h,j,'Z3',s.loads,'retained',len(info[2])if gap else len(info))
def counts():
    import json
    def size(node):
        name,items=node
        return 1 if name=='cut' else sum(size(child) for child in items)
    doc=o.data()[0]
    keys={f'{i}{j}{k}/{l}/{m}'for i,j,k,l,m in product(range(2),range(2),range(2),range(8),range(3))}
    assert set(doc)==keys|{'Y','Y2','C0','C1','C2','C3','area'}
    sizes=[sum(size(doc[k])for k in family)for family in (keys,set(doc)-keys)]
    for key in ('mixed8407100','mixed18407100'):
        sizes.append(sum(map(size,o.rk.file(key).values())))
    print('X/width-cap-area/mixed/mixed1',sizes)
    assert sizes==[1788,2879,687,814]
    s=o.Scheduler()
    assert [s.push(t)for t in [26715929]*4+[73284071]*4]==[2,3,0,1,1,0,2,0]
    assert s.loads==[173284071,100000000,100000000,26715929]
if __name__=='__main__':
    for f in (gates,logic,mixed,live,integrated,counts):
        if len(sys.argv)==1 or f.__name__ in sys.argv[1:]:f()



