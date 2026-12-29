"""Check the tightened peak, its arithmetic, affected prefix tables and direct Z data."""
from newh70 import *
import table70 as tb
def store(key):
    lib=folder/('peak'+key)
    lib.mkdir(exist_ok=True)
    payload={}
    for name,choices in keys.items():
        for k in choices:
            ref,delta,stats=json.loads((directory(key)/(k.replace('/','_')+'.json')).read_bytes())
            assert ref==k and delta is not None
            if delta:
                assert k not in payload
                payload[k]=delta
    data=gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0)
    with (lib/'prefix.gz').open('xb')as f:f.write(data)
    print('patches',len(payload),sum(map(len,payload.values())),sha256(data).hexdigest(),flush=True)
def prefix(key):
    doc=enable(key)
    beta,w,v,s,h=map(F,config[key])
    vc.checks(p,'.00190_.0585_'+config[key][0]+'_.05302_'+ '+'.join(config[key][1:]))
    # Both affine upper bounds strictly exceed both endpoints of the obstruction.
    assert v>=0 and s>=0 and 0<=w<=1
    for D,Q in [(F('.057234349674'),F('1.401941198921')),(F('.057743286747'),F('1.401356053810'))]:
        gap=min(beta-v/200000,beta-tail_charge[key]/200000-s*(D-h))-Q
        print('clearance',gap,float(gap))
        assert gap>0
    lib=folder/('peak'+key)
    data=(lib/'prefix.gz').read_bytes()
    payload=json.loads(gzip.decompress(data))
    calls=[]
    fun=p.more
    def count(*a):
        calls.append(None)
        return fun(*a)
    p.more=count
    affected=[]
    try:
        for k,m in group('prelim'):
            if calls:affected.append(k)
            calls.clear()
    finally:p.more=fun
    assert affected==['final/1/2']
    total=0;count0=0
    for name in keys:
        prev=source(name,key)
        runs=0
        gaps=[]
        for k,m in make(name):
            if name.startswith('mixed'):vc.zlocal(m,name=='mixed1')
            if k in payload:amend(prev[k],payload.pop(k))
            n,g=replay(m,prev[k])
            runs+=n;gaps.append(g);count0+=1
        print(name,len(gaps),runs,min(gaps),flush=True)
        total+=runs
    assert not payload and count0==30
    print('affected',count0,total,'unchanged',220,1788+535-48,'first 250 total',total+1788+535-48)
    print('prefix',sha256(data).hexdigest())
def decision(key,mode):
    enable(key)
    path=folder/('peak'+key)/(mode+'.gz')
    raw=path.read_bytes()
    digest,expect=json.loads(path.with_suffix('.verified').read_bytes())
    assert sha256(raw).hexdigest()==digest
    items,nodes=json.loads(gzip.decompress(raw))
    stats=tb.audit(mode,items,nodes)
    assert stats==expect
    print(mode,digest,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    key=sys.argv[1]
    for op in sys.argv[2:]:
        if op=='store':store(key)
        elif op=='prefix':prefix(key)
        else:decision(key,op)
