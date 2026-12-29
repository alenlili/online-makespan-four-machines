"""Short exact controls for common first-length interval elimination."""
from interval71 import *
def obs(v):return list(map(F,v.split()))
def show(name,z):
    print(name,'common',[(str(a),str(b))for a,b in shared(z)],'bands',
          [len(w[0])for w in z.values()],'polygons',[len(p)for _,w in z.values()for p in w.values()],flush=True)
def direct():
    f=F('2.34')
    ea=parts(obs('1 1 1 1 .8 .8 .116'))
    show('symmetric',ea)
    assert any(x<=f<=y for x,y in shared(ea))
    for i,(test,paths)in ea.items():
        for mask in paths.values():assert allows(mask,f,f)
        assert choose_second(ea,i,f,f) is None
    a=1+f
    g=F('1.0571')*a
    M=F('3.3878')
    Q=2*f
    assert (3-p.target)*M>=2*a+1 and a+g-1>=(1+p.target)*M
    assert a-p.target*M>=F('.8') and M-f>=F('.916')
    assert all(x>=0 for x in p.more(a,a,a,g,Q))
    assert p.blocks(a,a,a,g,Q)[-1]>=0
    assert choose_first(ea,f) is None
    no=parts(obs('1 1 1 1 .92 .92 .39'))
    show('over capacity',no)
    assert not shared(no)
    for i,(ok,paths)in no.items():assert not ok and all(not r for r in paths.values())
    assert choose_first(no,f)==0
    assert choose_second(no,0,f,f)==1
def seeds():
    packets=json.loads((home/'docs/height71/seed.json').read_bytes())
    seed=packets['seeds'][0]
    print('stored observation',seed,flush=True)
    data=parts(seed)
    show('stored',data)
    assert not shared(data)
    seen=set()
    for first,paths in data.values():
        for b,c in first:seen.update((b,(b+c)/2,c))
        for ps in paths.values():
            for h,(l,r) in ps:seen.update((l,r))
    for t in seen:
        i=choose_first(data,t)
        assert i is not None
        ps=data[i][1]
        checked={F(2),F(3)}
        for one in ps.values():
            for poly,(l,r) in one:
                if l<=t<=r:checked.update(-(c+x*t)/y for c,x,y in poly if y)
        for y in checked:assert choose_second(data,i,t,y) is not None
    print('tested first lengths',len(seen))
if __name__=='__main__':
    import json
    if not __debug__:raise RuntimeError('enable assertions')
    direct()
    seeds()
