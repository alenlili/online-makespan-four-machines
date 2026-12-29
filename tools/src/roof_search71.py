"""Look for a short proof excluding large Q+E directly, with one private Y copy."""
from roof71 import *
import time
def mk(mode,slope):
    z,_,_=model(mode,[])
    H,m,b,c,g,Q=[rank.p.at(z,n)for n in z.names[:6]]
    E=m+g-(1+rank.p.target)/4*(m+b+c+g)
    z.ge(Q+E-slope*m)
    return z
def nodes_for(z,tree):
    allrows=z.enumerate_rows()[0]
    found={}
    nodes=[]
    def emit(t):
        if id(t) in found:return found[id(t)]
        k,v=t
        if k=='cut':
            data=['cut',find_cut(allrows,v)]
        else:data=[int(k),[emit(child)for child in v]]
        result=found[id(t)]=len(nodes)
        nodes.append(data)
        return result
    emit(tree)
    return nodes
def check(mode,slope,nodes):
    orig=dag.model
    def get(kind,b):
        assert mode==kind and not b
        return mk(mode,slope),[],0
    try:
        dag.model=get
        return dag.verify(mode,[[],nodes])
    finally:dag.model=orig
def run(mode,slope,limit):
    from fast71 import Fast
    from collections import defaultdict
    from batch_memo71 import save,restore
    name=home/'tools/tmp/pre_8407100'
    z=mk(mode,slope)
    address0=address(z,name/'cache_roof')
    memo=defaultdict(list)
    restore(memo,address0)
    start=time.monotonic()
    class Budget(Exception):pass
    class Worker(Fast):
        def lp(self,base):
            if time.monotonic()-start>limit:raise Budget
            try:return super().lp(base)
            except ArithmeticError:
                self.options['presolve']=True
                try:return super().lp(base)
                finally:self.options['presolve']=False
    s=Worker(z,memo,80000)
    try:t=s.solve()
    except (Budget,ArithmeticError):
        save(s.memo,address0)
        print('checkpoint',mode,slope,s.steps,flush=True)
        return
    if not t:
        print('surviving',mode,slope,s.steps,*[round(x,12)for x in list(s.answer.values())[:7]],flush=True)
        fn=name/('live_'+mode+'_'+str(slope).replace('/','_')+'.json')
        if not fn.exists():fn.write_bytes(json.dumps(s.answer).encode())
        return
    nodes=nodes_for(z,t)
    h=check(mode,slope,nodes)
    raw=gzip.compress(json.dumps([str(slope),nodes],separators=(',',':')).encode(),6,mtime=0)
    fn=root/('roof_'+mode+'_'+str(slope).replace('/','_')+'.gz')
    with fn.open('xb')as f:f.write(raw)
    print('success',mode,slope,s.steps,fn.name,len(raw),hashlib.sha256(raw).hexdigest(),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    mode=sys.argv[1];assert mode in modes
    enable(mode)
    if sys.argv[2]=='check':
        raw=(root/sys.argv[3]).read_bytes()
        slope,nodes=json.loads(gzip.decompress(raw))
        check(mode,F(slope),nodes)
        print(mode,slope,hashlib.sha256(raw).hexdigest())
    else:run(mode,F(sys.argv[2]),int(sys.argv[3]))
