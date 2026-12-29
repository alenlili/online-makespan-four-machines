"""Select Y observations only on routes required by the smaller ordinary model."""
from ordinary71 import *
from dag_slim71 import replay,domcheck
import time
orig=dag.model
def loaded(mode,data,cacher=None):
    z=packet(mode)
    sy=rank.a.six()
    meta=[];hits=0
    p=rank.p
    for tag,tree,obs in data:
        assert tag in rank.a.tags
        count=[0]
        rows=p.projection(sy,tree,count)
        hits+=count[0]
        rank.a.apply_proof(z,tag,rank.a.core(rows,10**12))
        meta.append((sy,tree,rows))
    return z,meta,hits
def verify(mode,data):
    def fixed(which,b):
        assert which=='outside'
        return loaded(mode,b)
    try:
        dag.model=fixed
        return dag.verify('outside',data)
    finally:dag.model=orig

def dense(z,t,source,mode):
    nodes=nodes_for(z,t)
    n=len(z.groups)-len(source)
    keys=sorted({k-n for k,v in nodes if k!='cut'and k>=n})
    data=[source[i]for i in keys]
    y,opts,num=loaded(mode,data)
    r,g=z.enumerate_rows();s,h=y.enumerate_rows()
    assert z.rows==y.rows
    remap={i:i for i in range(len(z.rows))}
    assignments={j:i for i,j in enumerate([*range(n),*(n+k for k in keys)])}
    for i,j in assignments.items():
        for x,v in zip(g[i],h[j],strict=True):
            remap.update(zip(x,v,strict=True))
    assert all(r[i]==s[j]for i,j in remap.items())
    for node in nodes:
        if node[0]=='cut':
            node[1]=[[remap[i],w]for i,w in node[1]]
        else:node[0]=assignments[node[0]]
    return [data,nodes]

def storecover(mode,data):
    root.mkdir(exist_ok=True)
    fn=root/('cover_'+mode+'.gz')
    raw=gzip.compress(json.dumps(data,separators=(',',':')).encode(),6,mtime=0)
    stats=verify(mode,json.loads(gzip.decompress(raw)))
    with fn.open('xb')as f:f.write(raw)
    with fn.with_suffix('.verified').open('xb')as f:f.write(json.dumps([hashlib.sha256(raw).hexdigest(),stats]).encode())
    print('verified',mode,fn.name,len(raw),hashlib.sha256(raw).hexdigest(),flush=True)
def discover(mode,limit):
    from fast71 import Fast
    from quicks import vals,Search
    pool=home/'tools/tmp/pre_8407100'/('cover_'+mode)
    pool.mkdir(exist_ok=True)
    old=sorted(pool.glob('[0-9][0-9][0-9][0-9].json'))
    items=json.loads(old[-1].read_bytes()) if old else []
    z,_,_=loaded(mode,items)
    sy=rank.a.six()
    p=rank.p
    t0=time.monotonic()
    memo=defaultdict(list)
    class End(Exception):pass
    class Solver(Fast):
        def lp(self,base):
            if time.monotonic()-t0>limit:raise End
            try:return super().lp(base)
            except ArithmeticError:
                self.options['presolve']=True
                try:return super().lp(base)
                finally:self.options['presolve']=False
    for index in range(len(old),len(old)+55):
        solver=Solver(z,memo,30000)
        loc=address(z,pool/'cache')
        if not memo:restore(memo,loc)
        try:t=solver.solve()
        except (End,ArithmeticError):
            save(memo,loc)
            print('paused',mode,index,len(items),solver.steps,flush=True)
            return
        if t is not None:
            data=dense(z,t,items,mode)
            print('finished',mode,index,len(items),solver.steps,flush=True)
            storecover(mode,data)
            return
        w=solver.answer
        added=0
        for tag in ('01/','20/','00/'):
            u=vals(w,tag)
            obs=tuple(F(str(v))for v in u)
            s=Search(sy,obs,1800)
            try:tree=s.solve()
            except (AssertionError,RuntimeError):continue
            if tree is None:continue
            rows=p.projection(sy,tree)
            core=rank.a.core(rows,10**12)
            if max(r.dot(obs)for r in core)>=0:continue
            rank.a.apply_proof(z,tag,core)
            items.append([tag,tree,[str(i)for i in u]])
            added+=1
        print('step',mode,index,len(items),solver.steps,added,flush=True)
        if not added:
            gap=pool/'alive.json'
            if not gap.exists():gap.write_bytes(json.dumps(w).encode())
            return
        with (pool/f'{index:04d}.json').open('xb')as f:f.write(json.dumps(items,separators=(',',':')).encode())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    enable_slim()
    for mode in sys.argv[2:]:
        if sys.argv[1]=='check':
            fn=root/('cover_'+mode+'.gz')
            raw=fn.read_bytes()
            stats=verify(mode,json.loads(gzip.decompress(raw)))
            assert [hashlib.sha256(raw).hexdigest(),stats]==json.loads(fn.with_suffix('.verified').read_bytes())
        else:discover(mode,int(sys.argv[1]))
