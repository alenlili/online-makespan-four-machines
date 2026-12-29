"""Freeze and use the changed X-block rows without regenerating earlier certificates."""
from joint_table71 import p,root,rk,json,F,gzip,Path,sha256
from independent8408 import replay
import sys
from itertools import product
from functools import lru_cache
top=Path(__file__).resolve().parents[2]
folder=top/'tools/lib/next70'
src=top/'tools/tmp/nextx73284070'
fn=folder/'changed_x.gz'
def create():
    folder.mkdir(exist_ok=True)
    shifts=[];updates={};steps=0
    for k in range(8):
        row=[]
        for j in range(3):
            t,patch,s,cnt,work=json.loads((src/f'{k}{j}.json').read_bytes())
            assert not updates.keys()&patch.keys()
            updates.update(patch)
            steps+=work
            row.append(t)
        shifts.append(row)
    data=[shifts,updates]
    print('new inputs',len(updates),'repaired leaves',steps,'shifts',shifts)
    raw=gzip.compress(json.dumps(data,separators=(',',':')).encode(),6,mtime=0)
    with fn.open('xb')as f:f.write(raw)
    print('written',len(raw),sha256(raw).hexdigest())

@lru_cache(None)
def install():
    assert p.target==F('.73284071')
    p.target=F('.73284070')
    changes,extra=json.loads(gzip.decompress(fn.read_bytes()))
    assert len(changes)==8
    for k,arr in enumerate(changes):
        assert len(arr)==3 and all(type(t)is int and t>=0 for t in arr)
        if k<2:
            p.shift[k]=tuple(x-F(t,10**14)for x,t in zip(p.shift[k],arr,strict=True))
            assert min(p.shift[k])>0
        else:
            for j,t in enumerate(arr):p.extra[k-2][j][0]+=t
    old=rk.file('prefix8407100')
    assert extra.keys()<=old.keys()
    old.update(extra)
    return old
def xcheck():
    old=install()
    low=F(1);n=items=0
    for k,j in product(range(8),range(3)):
        for sel in product(range(2),repeat=3):
            key=''.join(map(str,sel))+f'/{k}/{j}'
            m=p.xmodel(k,j,sel)
            count,gap=replay(m,old[key])
            n+=count
            low=min(low,gap)
            items+=1
    assert items==192 and n==1788
    print('X',items,n,'minimum',low,float(low),sha256(fn.read_bytes()).hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    if sys.argv[1:]==['freeze']:create()
    else:xcheck()
