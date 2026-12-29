"""Exact replay of the second packet."""
from pathlib import Path
import json,sys,itertools
base=Path(__file__).resolve().parents[2]
parent=base/'tools/lib/turn71'
folder=base/'tools/lib/bend71'
code='.00190_.0585_1.40193_.05302_.6+.021+2.72+.057469'
def read(name):return json.loads(name.read_bytes())
def models():
    sys.path[:0]=[str(folder),str(base/'delivery/v8415')]
    import verify8407100 as v
    return v

def repeat():
    v=models()
    from independent8408 import replay
    total=0
    v.checks(v.p,code)
    for name,items in [('prefix',list(itertools.islice(v.p.models(),6))+[('area',v.cap())]),
                   ('prelim',v.prelim()),('mixed',(('m'+str(i),v.front(k))for i,k in enumerate(v.masks(),1))),
                   ('mixed1',(('j'+str(i),v.rk.rank_model(v.rk.subset(i)))for i in range(1,16)))]:
        filename=folder/(name+'8407100.json')
        if not filename.exists():
            assert 'fixed' not in sys.argv
            continue
        src=read(filename)
        n=count=0
        low=None
        for key,m in items:
            if name=='prefix':
                if key=='area':v.ylocal(m)
                elif key.startswith('C'):
                    seen=set(m.names[:5])|{'common'}
                    for j in '12':v.local(m,seen,lambda t:int(t.startswith(j)or t=='y2'+j))
                    v.local(m,seen|{'y20','y21','y22'},lambda t:int(t[:2]in ('02','12','21')))
                else:v.partitions('shift8415','Y' if key=='Y2' else key,m)
            elif name!='prelim':v.zlocal(m,name=='mixed1')
            i,r=replay(m,src.pop(key));n+=i;count+=1
            low=min(low or r,r)
        if name=='prefix':
            ref=read(parent/'prefix8407100.json')
            assert len(src)==192 and all(ref[k]==t for k,t in src.items())
        else:assert not src
        print(name,count,n,float(low),flush=True)
        total+=n
    print('rechecked leaves',total)

if __name__=='__main__':
    if not __debug__ or sys.argv[1:]!=['fixed']: raise SystemExit('require fixed and assertions')
    repeat()
