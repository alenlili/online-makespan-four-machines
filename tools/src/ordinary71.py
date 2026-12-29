"""Ordinary three responses below the exact short-pair cutoff. No observation bank."""
import sys,time,gzip,json
from roof_search71 import dag,model,root,home,address,nodes_for,hashlib,F,rank,enable_slim
from pinned_rows71 import pin
from direct_rows71 import insert
from batch_memo71 import restore,save
from collections import defaultdict

def trim(z):
    p=rank.p
    H,m,b,c,g,Q=[p.at(z,n)for n in z.names[:6]]
    T=m+b+c+g
    S=1+p.target
    q0=F('1.72')
    E=m+g-p.R/4*T
    Es=m+g-S/4*T
    assert p.R==F('1.73284') and S==F('1.73284071') and p.alpha==F('1.0093714')
    assert all(r in z.rows for r in (b-m,c-b,g-c,F('1.11')*m-g))
    assert 1-S*3/4<0 and F('2.11')-S*F('4.33')/4>F('.234')
    assert (S-p.R)*F('4.33')/4<F('0.000001')
    assert q0+F('.000001')<min(F('1.5')+F('.234'),1+F(68,93)/p.alpha)
    j=z.tags.index('pairU')
    assert z.groups[j]==[[Q-m-b+2*Es],[Q-F('1.5')*m],[Q-(1+F(68,93)/p.alpha)*m+Es]]
    z.ge(q0*m-Q-Es,Q-m-b+2*Es)
    z.groups.pop(j);z.tags.pop(j)
    for key in ('earliest','skip','denyH'):
        g0=z.groups[z.tags.index(key)]
        assert g0[:2]==[[Q-F('1.50')*m],[Q-(1+F(68,93)/p.alpha)*m+E]]
        del g0[:2]
    return H,m,b,c,g,Q

def packet(mode):
    z,_,_=model('outside',[])
    H,m,b,c,g,Q=trim(z)
    split,copy=mode.split('_')
    if split=='lo':z.ge(F('1.054')*m-g)
    elif split=='hi':z.ge(g-F('1.054')*m)
    elif split.startswith('o'):
        key=z.tags.index('outside')
        j=int(split[1:]);assert 0<=j<=4
        z.ge(*z.groups.pop(key)[j]);z.tags.pop(key)
    else:assert split=='all'
    if copy!='none':
        for name in copy.split('+'):
            s=name[:2]+'/'
            assert s in rank.a.tags
            sy=rank.a.six()
            if name[2:]=='p':pin(z,s,sy,rank.a,rank.p)
            else:
                assert name[2:] in ('','f')
                insert(z,s,sy,rank.a,rank.p,('rank',)if name[2:]=='' else ())
    return z

def check(mode,nodes):
    original=dag.model
    def mk(which,b):
        assert which=='outside' and not b
        return packet(mode),[],0
    try:
        dag.model=mk
        return dag.verify('outside',[[],nodes])
    finally:dag.model=original

def store(mode,nodes):
    root.mkdir(exist_ok=True)
    fn=root/('ordinary_'+mode+'.gz')
    data=gzip.compress(json.dumps(nodes,separators=(',',':')).encode(),6,mtime=0)
    with fn.open('xb')as f:f.write(data)
    note=check(mode,json.loads(gzip.decompress(fn.read_bytes())))
    with fn.with_suffix('.verified').open('xb')as f:
        f.write(json.dumps([hashlib.sha256(data).hexdigest(),note]).encode())
    print('verified',mode,fn.name,len(data),hashlib.sha256(data).hexdigest(),flush=True)

def run(mode,limit):
    from fast71 import Fast
    z=packet(mode)
    dag.check.zlocal(z,False)
    path=home/'tools/tmp/pre_8407100'
    memo=defaultdict(list)
    loc=address(z,path/'cache_ord')
    restore(memo,loc)
    t0=time.monotonic()
    class End(Exception):pass
    class Solver(Fast):
        def lp(self,base):
            if time.monotonic()-t0>limit:raise End
            try:return super().lp(base)
            except ArithmeticError:
                self.options['presolve']=True
                try:return super().lp(base)
                finally:self.options['presolve']=False
    worker=Solver(z,memo,40000)
    print('start',mode,len(z.names),len(z.rows),len(z.groups),flush=True)
    try:t=worker.solve()
    except (End,ArithmeticError):
        save(memo,loc);print('budget',mode,worker.steps,flush=True);return
    if t is None:
        w=worker.answer
        print('alive',mode,worker.steps,*(round(v,10)for v in list(w.values())[:7]),flush=True)
        fn=path/('live_ord_'+mode+'.json')
        if not fn.exists():fn.write_bytes(json.dumps(w).encode())
        return
    save(memo,loc)
    print('done',mode,worker.steps,flush=True)
    store(mode,nodes_for(z,t))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    enable_slim()
    for mode in sys.argv[2:]:
        if sys.argv[1]=='check':
            fn=root/('ordinary_'+mode+'.gz')
            data=fn.read_bytes()
            record=check(mode,json.loads(gzip.decompress(data)))
            assert [hashlib.sha256(data).hexdigest(),record]==json.loads(fn.with_suffix('.verified').read_bytes())
        else:run(mode,int(sys.argv[1]))
