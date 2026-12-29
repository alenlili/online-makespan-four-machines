"""Tight upper envelope for the earlier pair, conditional on the ordinary three Z responses."""
from dag_direct71 import *
import dag_slim71 as dag

def load_nodes():
    fn=root/'pair2_outside.json.gz'
    data=fn.read_bytes()
    assert hashlib.sha256(data).hexdigest()=='a99523e1e2f3cacd6d19b3e30839ddcc2904702a0f11f040faa5e82157b00716'
    b,nodes=json.loads(gzip.decompress(data))
    assert b==[]
    return nodes

def base():
    z,opts,_=model('outside',[])
    H,m,b,c,g,Q=[rank.p.at(z,n) for n in z.names[:6]]
    E=m+g-(1+rank.p.target)/4*(m+b+c+g)
    assert m-F('.1')*H in z.rows
    return z,m,Q+E

def incidence(nodes,z):
    rows,g=z.enumerate_rows()
    n=len(z.rows)
    needed=[None]*len(nodes)
    needed[-1]=set(range(n))
    for i in reversed(range(len(nodes))):
        group,items=nodes[i]
        if group=='cut':continue
        for child,ex in zip(items,g[group],strict=True):
            sub=needed[i].union(ex)
            if needed[child] is None:needed[child]=sub
            else:needed[child].intersection_update(sub)
    return needed

def discover(name):
    import numpy as np
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    from warnings import filterwarnings
    filterwarnings('ignore',message='Unrecognized options')
    z,m,term=base()
    nodes=load_nodes()
    active=incidence(nodes,z)
    n=len(z.rows)
    idx=z.rows.index(m-F('.1')*rank.p.at(z,'H'))
    rows=z.enumerate_rows()[0]
    mat=np.zeros((len(rows),len(z.names)))
    for i,row in enumerate(rows):
        for k,t in row.items():mat[i,k]=-float(t)
    sp=csr_matrix(mat)
    obj=np.zeros(len(z.names))
    for i,t in term.items():obj[i]=-float(t)
    bounds=[(0,None)]*len(z.names)
    bounds[1]=(1,1)
    values=[]
    for i,(key,items) in enumerate(nodes):
        if key!='cut':continue
        kept=sorted(active[i])
        r=linprog(obj,A_ub=sp[kept],b_ub=np.zeros(len(kept)),bounds=bounds,method='highs-ds',
                  options=dict(threads=1,presolve=True,primal_feasibility_tolerance=1e-9,dual_feasibility_tolerance=1e-9))
        if not r.success:
            if r.status==2:
                q=linprog(obj*0,A_ub=sp[kept],b_ub=np.zeros(len(kept)),bounds=bounds,
                          method='highs-ds',options=dict(threads=1,presolve=False))
                assert q.status==2
                basis=[(v-int(v>n),w) for v,w in items if v!=n]
                scale=sum(w for v,w in items if v==n)
                assert scale>0
                values.append((1.725,i,basis,scale))
                continue
            raise RuntimeError(r.message)
        scale=10**15
        basis=[(v,round(-float(w)*scale))for v,w in zip(kept,r.ineqlin.marginals,strict=True)if w<-1e-15]
        values.append((-r.fun,i,basis,scale))
    print('cuts',len(values),'best and worst objectives',min(x[0]for x in values),max(x[0]for x in values),
          'below 1.71',sum(x[0]<1.71 for x in values),flush=True)
    print('tail',sorted((x,i)for x,i,_,_ in values)[-10:],flush=True)
    with name.open('xb')as f:f.write(json.dumps(values,separators=(',',':')).encode())

def finish(values):
    z,m,term=base()
    rows=z.enumerate_rows()[0]
    n=len(z.rows)
    threshold=0
    nodes=load_nodes()
    idx=z.rows.index(m-F('.1')*rank.p.at(z,'H'))
    for value,i,basis,scale in values:
        assert nodes[i][0]=='cut'
        c=scale*term
        for j,w in basis:c+=w*rows[j]
        charge=c.get(0,0)+100*sum(max(0,v)for j,v in c.items()if j>1)
        pad=max(1,(10*charge)//1+1)
        threshold=max(threshold,F(c.get(1,0)+pad,scale))
        nodes[i][1]=[[j+int(j>=n),w]for j,w in basis]+[[idx,int(pad)],[n,scale]]
    print('exact sufficient slope',threshold,float(threshold),flush=True)
    return threshold,nodes

def checkpack(slope,packet):
    original=dag.model
    def lifted(mode,b):
        assert not b and mode=='outside'
        z,m,term=base()
        z.ge(term-slope*m)
        return z,[],0
    try:
        dag.model=lifted
        return verify('outside',packet)
    finally:dag.model=original

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    enable('outside')
    tmp=home/'tools/tmp/roof71.json'
    proof=root/'roof71.json.gz'
    if sys.argv[1:]==['find']:
        if not tmp.exists():discover(tmp)
        slope,nodes=finish(json.loads(tmp.read_bytes()))
        checkpack(slope,[[],nodes])
    elif sys.argv[1:]==['build']:
        slope,nodes=finish(json.loads(tmp.read_bytes()))
        checkpack(slope,[[],nodes])
        with proof.open('xb')as f:f.write(gzip.compress(json.dumps([str(slope),nodes],separators=(',',':')).encode(),6,mtime=0))
    else:
        slope,nodes=json.loads(gzip.decompress(proof.read_bytes()))
        checkpack(F(slope),[[],nodes])
        print(slope,hashlib.sha256(proof.read_bytes()).hexdigest())
