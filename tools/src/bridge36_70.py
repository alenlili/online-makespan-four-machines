"""Compare ordinary event assignments in the fixed high region. Verifier uses only rationals."""
from knee70 import *
from math import gcd
def prepare():
    z,x=combined()
    ix=select(z,x)
    k,h=moves(z,ix)
    for i,t in enumerate(z.tags):
        if t.endswith('tilt') and ix[i]==2:ix[i]=1
    def attach(arm):
        picks=ix[:];picks[k]=arm
        rows,changes=subproblem(z,picks,k,h,arm)
        assert len(changes)==(arm==5)
        return rows
    return z,k,ix,attach
def find(arm,z,k,ix,attach):
    import warnings,numpy as np
    from scipy.sparse import csr_matrix
    from scipy.optimize import linprog
    from blocked70 import rational
    warnings.simplefilter('ignore')
    rows=attach(arm)
    n=len(z.names)
    rows.extend({i:F(1)}for i in range(1,n))
    j=next(i for i,r in enumerate(rows)if r is z.groups[k][arm][0])
    mat=np.zeros((len(rows),n))
    for i,row in enumerate(rows):
        for a,b in row.items():mat[i,a]=b
    obj=mat[j,1:].copy()
    opt=dict(presolve=False,threads=1,dual_feasibility_tolerance=1.e-10,primal_feasibility_tolerance=1.e-10)
    A=csr_matrix(-mat[:,1:])
    res=linprog(-obj,A_ub=A,b_ub=mat[:,0],bounds=(0,100),method='highs-ds',options=opt)
    if not res.success:
        print('initial',res.message,flush=True)
        return
    w=np.r_[1.,res.x]
    print('arm',arm,'D,Q',w[4]/w[1]-1,w[5]/w[1],flush=True)
    for it in range(3):
        v=[F(str(h))for h in w]
        scale=10**9
        c=[float(sum(v[i]*u for i,u in r.items())*scale)for r in rows]
        rr=linprog(-obj,A_ub=A,b_ub=c,bounds=(-10**3,10**3),method='highs-ds',options={**opt,'primal_feasibility_tolerance':1.e-7})
        if rr.success:
            print('polish',it,max(abs(rr.x)),flush=True)
            w[1:]+=rr.x/scale
        else:
            print('polish',it,rr.message,flush=True)
            break
        y=rational(rows,w,5.e-15)
        errs=[(float(e),i)for i,r in enumerate(rows)if(e:=sum(y[a]*b for a,b in r.items()))<0]
        if errs:
            print('violations',len(errs),sorted(errs)[:4],flush=True)
            continue
        verify(z,k,ix,arm,y)
        data=gzip.compress(json.dumps(list(map(str,y)),separators=(',',':')).encode(),mtime=0)
        with (folder/f'plain{arm}.gz').open('xb')as f:f.write(data)
        print('exact',len(data),sha256(data).hexdigest())
        return
def verify(z,k,ix,arm,x):
    assert len(x)==len(z.names)==406
    assert x[0]==1 and min(x)>=0 and max(x)<100
    value=lambda row:sum(x[j]*w for j,w in row.items())
    assert all(value(row)>=0 for row in z.rows)
    for i,(key,parts,j)in enumerate(zip(z.tags,z.groups,ix,strict=True)):
        if key.endswith('tilt'):assert j<2
        assert all(value(row)>=0 for row in parts[j if i!=k else arm])
    H,m,b,c,d,Q,y=x[:7]
    print('ordinary witness',arm,'B,C,D,Q',*[float(v/m)for v in (b-m,c-m,d-m,Q)],flush=True)
    print('threshold slack/m',float(value(z.groups[k][arm][0])/m),'Q minus linear',float((Q+F('1.15')*(d-m))/m),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    z,k,ix,attach=prepare()
    for arm in [4,5]:
        path=folder/f'plain{arm}.gz'
        if sys.argv[1:]==['create'] and not path.exists():find(arm,z,k,ix,attach)
        else:verify(z,k,ix,arm,list(map(F,json.loads(gzip.decompress(path.read_bytes())))))
