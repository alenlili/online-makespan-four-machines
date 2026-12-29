"""Complete peak b with the missing Z2 choice. The proof reads exact fractions only."""
from interior70 import *
import contextlib

@contextlib.contextmanager
def middle():
    nh.enable('b')
    z=make()
    prior=rk.sides
    rk.sides=('10/','11/')
    try:yield z
    finally:rk.sides=prior

def candidate(z,pub):
    from stranded70 import repair
    x=[F(str(u)) for u in json.loads((nh.top/'tools/tmp/interiormid70.json').read_bytes())]
    assert len(x)==len(z.names)
    ix=[max(range(len(g)),key=lambda j:min(row.dot(x)for row in g[j]))for g in z.groups]
    weak,strict=build(z,x,ix)
    for k,v in enumerate(pub[1:],1):
        d=p.at(z,z.names[k])-v*p.at(z,'H')
        weak.extend([d,-d])
    rows=[h for g in strict.values()for h in g]
    r=lp(weak,rows,len(x))
    assert r.success,r.message
    print('search margin',-r.fun,flush=True)
    for minimum in (35,10,1):
        if -r.fun<minimum*1.e-9:continue
        system=weak+[h-F(minimum,10**9)*p.at(z,'H') for h in rows]+[{j:1}for j in range(1,len(x))]
        v=repair(system,[1.,*map(float,r.x[:-1])])
        if v is None:continue
        for tol in (7.e-15,5.e-14,1.e-12):
            y=rational(system,v,tol)
            if y[:7]!=pub:continue
            if any(sum(v*y[j]for j,v in row.items())<0 for row in system):continue
            return gzip.compress(json.dumps([ix,list(map(str,y))],separators=(',',':')).encode(),mtime=0)
    raise ArithmeticError('no strict point')

def run6(create):
    raw4=(lib/'interior4.gz').read_bytes()
    assert sha256(raw4).hexdigest()=='3826a152cec9253e502e6697859dd99c0bc97fe6067fe75f5d8170c09a793ade'
    pub=list(map(F,json.loads(gzip.decompress(raw4))))[:7]
    file=lib/'interior2.gz'
    with middle()as z:
        raw=candidate(z,pub)if create else file.read_bytes()
        ix,values=json.loads(gzip.decompress(raw))
        y=list(map(F,values))
        assert y[:7]==pub and z.names[:7]==['H','aU','bU','cU','gU','QU','y']
        assert len(ix)==len(z.groups)and all(0<=a<len(g)for a,g in zip(ix,z.groups,strict=True))
        weak,strict=build(z,y,ix)
        levels=validate(z,y,{},ix,y,weak,strict,False)
        if not create:
            assert sha256(raw).hexdigest()=='36bdb130f4101a8fb66e722b94bc4cd943ea6750bf4557d364fb9f99d7c5922f'
            assert min(levels.values())==F(1,10**8)
        assert min(levels.values())>=F(1,10**9)
        print('bytes',len(raw),'sha256',sha256(raw).hexdigest())
        if create:
            with file.open('xb')as f:f.write(raw)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    run6(sys.argv[1:]==['create'])
