"""Check the new prefix routes and constants, including the six-path C1."""
from fractions import Fraction as F
from itertools import product
import online8407100 as o
import verify8407100 as vc
from pathlib import Path
import json

def checks():
    p=vc.p
    assert p.target==o.target==F('0.73284071') and p.alpha==o.alpha==F('1.0093714')
    assert p.r==o.r==F('.00709956') and vc.earlier()
    vc.comparisons()
    h=o.rules.h;w=o.rules.W
    assert 2*h/(w+2*o.q)==F(46568,170037)>F('.272')
    assert (1-o.q)+(1-o.R/4)*o.r<F('.272')
    assert 1-F('.3004')>F('.699')
    assert (o.gamma/F('.29625')>3)and o.gamma/(F('.29625')-F('.002049')/2)<F('3.42')
    assert 2*F('.699')>F('1.026')
    assert F('.699')+2*(1-F('.305'))*F('.282')>F('1.026')
    old=json.loads((o.project/'tools/lib/turn71/prefix8407100.json').read_bytes())
    new=o.data()[0]
    keys=[k for k in new if '/'in k]
    assert len(keys)==192 and all(old[k]==new[k]for k in keys)
    print('N bound',2*h/(w+2*o.q),'X trees linked',len(keys))
    # Each capacity now calls the same six-route chooser. Check the observations
    # at which the decision is taken before variable ownership changes.
    jobs=[F('2.24'),F('2.34'),F('2.41')]
    cnt=0
    for i in range(4):
        m=o.capmodel(i)
        assert all(k in m.names for k in ('y20','y21','y22','10/Q','12/Q'))
        for x in jobs:
            vals=[F(1)]*4
            seen=dict(zip(m.names[:5],(*vals,x),strict=True))
            seen['common']=o.value(o.caps[i],vals)
            j,note=o.choose_six(m,new['C'+str(i)],seen)
            assert isinstance(note,o.Plan) and j in (0,1,2)
            for y in jobs:
                assert o.regular_second(note,y)in (0,1)
                cnt+=1
    # A call to the actual front of C1, with the C0 threshold strictly missed.
    hist=list(map(F,['.91','.90','.90','.84','.12','.10','.09','.08']))
    vals=[F(1)]*4
    j,note=o.yfirst(vals,F('2.34'),hist)
    assert isinstance(note,o.Plan)
    assert note.seen['common']==F('1.91')and o.ysecond(note,F('2.34'))in (0,1)
    print('capacity second decisions',cnt,'C1 gated rank',j)
    for nums in [('1','1.003','1.003','1.006'),('1','1.001','1.002','1.002')]:
        vals=list(map(F,nums))
        for x in jobs:
            j,note=o.yfirst(vals,x,hist)
            for y in jobs:assert o.ysecond(note,y)in (0,1)
    print('other Y decisions',18)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    checks()
