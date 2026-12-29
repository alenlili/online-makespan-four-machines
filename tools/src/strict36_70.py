"""Rebuild the single six-reply model and verify the peak-b point in exact arithmetic."""
from extension70 import *
from join36_70 import tags

def full():
    nh.enable('b')
    s=make(rk.sides)
    with middle()as t:
        ab=[(lib/('interior%d.gz'%i)).read_bytes()for i in (4,2)]
        assert [sha256(x).hexdigest()for x in ab]==[
            '3826a152cec9253e502e6697859dd99c0bc97fe6067fe75f5d8170c09a793ade',
            '36bdb130f4101a8fb66e722b94bc4cd943ea6750bf4557d364fb9f99d7c5922f']
        x,y=[json.loads(gzip.decompress(v))for v in ab]
        a=dict(zip(s.names,map(F,x),strict=True))
        b=dict(zip(t.names,map(F,y[1]),strict=True))
        assert set(a)&set(b)==set(s.names[:7])and all(a[k]==b[k]for k in s.names[:7])
        a.update(b)
    z=make(tags)
    assert len(z.names)==len(set(z.names))==406 and set(z.names)==set(a)
    return z,[a[k]for k in z.names],a

def prehistory_test(w):
    # A specific old-job profile compatible only with the public U summary.
    # This does not assert the existence of the corresponding earlier F0 placements.
    import runpy
    mod=runpy.run_path(str(nh.top/'tools/lib/handoff70/u4/u4.py'))
    assert mod['R']==p.R==F('1.73284')
    m,b,c,g,Q=[w[k]for k in ('aU','bU','cU','gU','QU')]
    r=m-Q/2
    U=[Q/2,Q/2,c-r,g-r]
    W=[F('.0319')]*3+[F('.03243')]
    assert sum(sorted(U)[:2])==Q and [u+r for u in U]==[m,b,c,g]
    assert min(U)>max(W)and min(W)>r-min(W)>0
    earlier=[r-t for t in W]
    assert mod['from_prefix'](m,b,g,earlier+W+U)
    assert not mod['exclude'](m,b,g,U[0],U[2],U[3],F('.020'),max(W))
    print('conditional U4 gate, summary-compatible profile rejected, other W1 outside gate')

def check():
    z,v,w=full()
    assert len(z.rows)==3351 and len(z.groups)==280 and p.target==F('.73284070')
    saved=rk.sides
    rk.sides=tags
    try:
        ix=choose(z,v,{})
        weak,strict=build(z,v,ix)
        levels=validate(z,v,{},ix,v,weak,strict,False)
    finally:rk.sides=saved
    assert len(weak)==4160 and sum(map(len,strict.values()))==779
    assert min(levels.values())>=F(1,10**8)
    assert min(levels['mean actual'],levels['mean alternative'])==F(1,10**8)
    assert [ix[z.tags.index(k)]for k in ('pairU','earliest','skip','denyH','01/live/02/rank')]==[0,8,3,4,0]
    events=Counter(i for k,i in zip(z.tags,ix,strict=True)if k.endswith('/tilt'))
    assert events=={0:34,2:8}
    H,m,b,c,g,Q,y=v[:7]
    assert m==b and g+y<F('1.00754')*H
    assert Q-F('1.401945')*m-F('.6')*(b-m)+F('.09')*(c-m)>F('0.0000000369')
    key='01/live/02/'
    h1=w['01/V']+w['01/live/y1'];h2=w['01/S']+w['01/live/y20'];h3=w['01/J']+w[key+'y3']
    assert [h1,h3,h2]==[w[key+h]for h in 'abc']
    assert h3-h1>F('.0005215')and h2-h3>F('.00001439')
    print('job ranks 01/live/02, gaps',float(h3-h1),float(h2-h3))
    print('single model, rows with options and equalities',len(weak),'event counts',dict(events))
    print('height at third low rank',float(g+y),'below both auxiliary Z2 thresholds')
    prehistory_test(w)
    return w
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    check()
