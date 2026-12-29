"""Reconstruct and check all 51 preliminary and mixed tables in the 70 trial."""
from rescue70 import group
from packet70 import parameters,folder,rk,vc,replay,amend,gzip,json,sha256
from functools import lru_cache
sets=('prelim','mixed','mixed1')
@lru_cache(None)
def table(name):
    assert name in sets
    parameters()
    original=rk.file(name+'8407100')
    data=(folder/(name+'.gz')).read_bytes()
    patches=json.loads(gzip.decompress(data))
    for key,pt in patches.items():amend(original[key],pt)
    return original
def check():
    total=0
    for name in sets:
        data=(folder/(name+'.gz')).read_bytes()
        patches=json.loads(gzip.decompress(data))
        doc=table(name)
        count=0
        seen=set()
        margins=[]
        for key,m in group(name):
            assert key not in seen
            seen.add(key)
            if name!='prelim':vc.zlocal(m,name=='mixed1')
            n,gap=replay(m,doc[key])
            margins.append(gap)
            count+=n
        assert set(doc)==seen and len(seen)==dict(zip(sets,[29,7,15]))[name]
        print(name,len(seen),sum(len(t)for t in patches.values()),count,min(margins),sha256(data).hexdigest(),flush=True)
        total+=count
    print('preliminary and mixed',total,'including X and gates',total+1788+2924)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    check()
