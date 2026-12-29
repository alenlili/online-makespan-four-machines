"""Exact replay of the first packet. No table discovery."""
from pathlib import Path
import sys,json
base=Path(__file__).resolve().parents[2]
resolved=base/'tools/lib/turn71'
sys.path[:0]=[str(resolved),str(base/'delivery/v8415')]
from verify8407100 import *
ver='8407100'
code='.00155_.05776_1.40189_.05302_.6+.08+1.1'
def limited():
    if not __debug__:raise RuntimeError('enable assertions')
    from independent8408 import replay
    comparisons();numeric();assert earlier()
    checks(p,code)
    cnt=0;total=0
    for name,models in [('prefix',list(p.models())+[('area',cap())]),('prelim',prelim()),
                        ('mixed',(('m'+str(i),front(k))for i,k in enumerate(masks(),1))),
                        ('mixed1',(('j'+str(i),rk.rank_model(rk.subset(i)))for i in range(1,16)))]:
        if not (resolved/(name+ver+'.json')).is_file():continue
        doc=rk.file(name+ver)
        n=len(doc);here=0;d=None
        for k,m in models:
            if name=='prefix':
                if k=='area':ylocal(m)
                elif k.startswith('C'):
                    seen=set(m.names[:5])|{'common'}
                    for j in '12':local(m,seen,lambda t:int(t.startswith(j)or t=='y2'+j))
                    local(m,seen|{'y20','y21','y22'},lambda t:int(t[:2]in ('02','12','21')))
                else:partitions("shift8415","Y" if k=="Y2" else k,m)
            elif name!='prelim':zlocal(m,name=='mixed1')
            k0,w=replay(m,doc.pop(k))
            here+=k0
            d=min(d or w,w)
        assert not doc
        print(name,n,here,d,float(d),flush=True)
        cnt+=n;total+=here
    print('checked subset',cnt,total)
if __name__=='__main__':
    if sys.argv[1:]!=['--fixed','partial']: raise SystemExit('use --fixed partial')
    limited()
