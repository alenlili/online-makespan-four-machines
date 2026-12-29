"""Repair conditional leaves without changing any branch whose integer slack still works."""
from packet70 import *
from independent8408 import integer_rows
from collections import defaultdict,Counter
from time import monotonic
def group(name):
    if name=='prelim':yield from rk.a.prelim()
    if name=='mixed':
        for i,k in enumerate(rk.a.masks(),1):yield 'm'+str(i),rk.a.front(k)
    if name=='mixed1':
        for i in range(1,16):yield 'j'+str(i),rk.rank_model(rk.subset(i))
def recover(m,proof,deadline):
    from fast71 import Fast
    from repaircut import precise
    import numpy as np
    rows,g,den=integer_rows(m)
    class Refit(Fast):
        def lp(self,base):
            if monotonic()>deadline:raise TimeoutError
            try:return super().lp(base)
            except ArithmeticError:
                self.options['presolve']=True
                try:return super().lp(base)
                finally:self.options['presolve']=False
    from quicks import Quick
    s=(Refit if g else Quick)(m,defaultdict(list),14000)
    cnt=Counter();changes={}
    class Point(Exception):pass
    def visit(t,active,done):
        k,parts=t
        if k!='cut':
            for node,ix in zip(parts,g[k],strict=True):
                visit(node,active+ix,done|{k})
            return
        cnt['leaves']+=1
        v=[0]*len(m.names)
        for i,w in parts:
            for j,x in rows[i]:v[j]+=w*x
        if v[0]+100*sum(max(0,h)for h in v[1:])<0:return
        todo=np.array([k not in done for k in range(len(g))],dtype=bool)
        a=s.visit(active,frozenset(active[s.bound:]),done,todo) if g else s.visit2(active,frozenset(),set())
        if a is None:raise Point
        precise(m,a[0])
        changes[str(cnt['leaves'])]=a[0]
        t[:]=a[0]
    try:visit(proof,list(range(len(m.rows))),frozenset())
    except Point:return None,s.answer,s.steps
    n,h=replay(m,proof)
    return changes,[n,str(h)],s.steps
def run(name,seconds):
    parameters()
    table=rk.file(name+'8407100')
    work=top/'tools/tmp/fitmix70'/name
    work.mkdir(parents=True,exist_ok=True)
    end=monotonic()+seconds
    for k,m in group(name):
        path=work/(k.replace('/','_')+'.json')
        if path.exists():continue
        try:patch,info,steps=recover(m,table[k],end)
        except TimeoutError:print('paused',name,k,flush=True);return
        print(name,k,steps,'live'if patch is None else (len(patch),info[0]),flush=True)
        with path.open('xb')as f:f.write(json.dumps([k,patch,info],separators=(',',':')).encode())
    saved=[json.loads(f.read_bytes())for f in work.glob('*.json')]
    failed=[k for k,p,o in saved if p is None]
    print(name,len(saved),'live',failed,flush=True)
    if not failed:
        output=folder/(name+'.gz')
        with output.open('xb')as f:f.write(gzip.compress(json.dumps({k:v for k,v,h in saved if v},separators=(',',':')).encode(),mtime=0))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    for name in sys.argv[2:]:run(name,int(sys.argv[1]))
