"""Rational checking of possible open points after fitting a revised H ceiling."""
from middle70 import *
import newh70 as nh
from blocked70 import polish,rational
def repair(rows,vec):
    import numpy as np,warnings
    from scipy.optimize import linprog
    from scipy.sparse import csr_matrix
    warnings.simplefilter('ignore')
    A=np.zeros((len(rows),len(vec)))
    v=list(map(lambda w:F(str(w)),vec))
    residual=[]
    for i,r in enumerate(rows):
        for j,h in r.items():A[i,j]=-h
        residual.append(float(sum(c*v[j] for j,c in r.items())))
    obj=np.zeros(len(vec)-1)
    obj[0]=1.401945-.6+.09
    obj[1]=.6;obj[2]=-.09;obj[4]=-1
    for scale in (10**8,10**6):
        data=linprog(obj,A_ub=csr_matrix(A[:,1:]),b_ub=np.array(residual)*scale,bounds=(-1.e-4*scale,1.e-4*scale),method='highs-ds',options=dict(threads=1,presolve=False,primal_feasibility_tolerance=1.e-7))
        print('repair',scale,data.message,flush=True)
        if data.success:return [1.,*map(float,np.array(vec[1:])+data.x/scale)]
    return None
def candidate(m,known):
    vec=[known[k]for k in m.names]
    value=lambda r:sum(float(h)*vec[i]for i,h in r.items())
    best=lambda g:max(g,key=lambda part:min(map(value,part)))
    rows=list(m.rows)
    for group in m.groups:rows.extend(best(group))
    rows.extend({i:1}for i in range(1,len(vec)))
    bad=sorted((value(r),i)for i,r in enumerate(rows)if value(r)<-1.e-8)
    print('float minimum',min(map(value,rows)),len(bad),bad[:4],flush=True)
    if bad:return
    vec=repair(rows,vec)
    if vec is None:return
    for tol in (7.e-15,5.e-14,1.e-12):
        x=rational(rows,vec,tol)
        errs=[(float(a),i)for i,r in enumerate(rows)if(a:=sum(h*x[j]for j,h in r.items()))<0]
        if not errs:return x
        print('residuals',len(errs),sorted(errs)[:3],flush=True)
def check(m,x):
    assert len(m.names)==len(x) and x[0]==1 and min(x)>=0 and max(x)<=100
    value=lambda r:sum(x[i]*u for i,u in r.items())
    assert min(map(value,m.rows))>=0
    assert all(max(min(map(value,part)) for part in g)>=0 for g in m.groups)
    H,a,b,c,g,Q,y=x[:7]
    print('actual witnesses',len(m.names),len(m.rows),len(m.groups),'public',*map(float,x[:7]))
    print('B C D Q',*[float(t/a)for t in (b-a,c-a,g-a,Q)])
    for n in ['pairU','earliest','skip','denyH']:
        candidates=m.groups[m.tags.index(n)]
        print(n,[(j,float(v/a))for j,q in enumerate(candidates)if(v:=min(map(value,q)))>=0])
def discover(code,m,loc):
    from probe70 import ExactInput,vals
    path=next(loc.glob('*/rounds/live.json'))
    w=json.loads(path.read_bytes())
    sy=six()
    for t in rk.sides:
        s=ExactInput(sy,vals(w,t),2000)
        assert s.solve()is None
        for key in sy.names[7:]:w[t+'live/'+key]=s.answer[key]*w[t+'V']
        u=t+'live/'
        X=w[t+'J']+w[u+'y1']
        path='10/'if 2*X>=w[t+'V']+w[t+'S']+2*w[u+'y21']else'12/'
        for i,j in zip('abcgQC','abcdQC'):w[t+i]=w[u+path+j]
    x=candidate(m,w)
    if not x:return
    check(m,x)
    raw=gzip.compress(json.dumps(list(map(str,x)),separators=(',',':')).encode(),mtime=0)
    with (folder/('peak'+code)/'point4.gz').open('xb')as f:f.write(raw)
    print('sha256',sha256(raw).hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    code=sys.argv[1]
    nh.enable(code)
    m=make(rk.sides)
    if sys.argv[2:]==['find']:discover(code,m,nh.top/'tools/tmp'/('peaks70'+code)/'high')
    else:
        buf=(folder/('peak'+code)/'point4.gz').read_bytes()
        check(m,list(map(F,json.loads(gzip.decompress(buf)))))
        print('sha256',sha256(buf).hexdigest())
