"""Recover a rational feasible point of a strengthened high relaxation, if present."""
from table70 import *
from pathlib import Path
def six():
    m=rk.a.six()
    jt.normalize(m,p)
    hull.ev.attach(m,p,[t+'/'for t in jt.height.read()],'d')
    jt.height.attach(m,p)
    return m
def high():
    enable()
    z,tags=jt.shared('high')
    hull.ev.attach(z,p,tags,'g')
    m=six()
    for t in tags:jt.insert(z,t,m,rk.a,p)
    return z,m
def verify(z,x):
    assert len(x)==len(z.names) and x[0]==1 and all(0<=v<=100 for v in x)
    def value(d):return sum(v*x[k] for k,v in d.items())
    assert min(map(value,z.rows))>=0
    assert all(max(min(map(value,a))for a in parts)>=0 for parts in z.groups)
    print('joint high',len(x),'rows',len(z.rows),'groups',len(z.groups),'maximum bits',max(max(t.denominator.bit_length(),t.numerator.bit_length())for t in x))
    print('public coordinates',*map(str,x[:7]))
    H,m,b,c,g,Q,y=x[:7]
    print('Q/m',Q/m,'H threshold excess',(Q-F('1.40193')*m-F('.6')*(b-m)+F('.021')*(c-m))/m,'gap',(c-b)/m)
def rational(rows,w,tol):
    # Exact sparse elimination in order of distance, with homogeneous scale column last.
    a=[]
    for row in rows:
        n=sum(abs(float(v))for v in row.values())
        if not n:continue
        d=abs(sum(float(v)*w[k]for k,v in row.items()))/n
        if d<=tol:a.append((d,row))
    piv={};index={}
    skipped=0
    for gap,row in sorted(a,key=lambda a:a[0]):
        v={i:F(k)for i,k in row.items()if k}
        while v:
            j=min((i for i in v if i in piv),key=index.get,default=None)
            if j is None:break
            b=v[j]
            for i,y in piv[j].items():
                v[i]=v.get(i,0)-y*b
                if not v[i]:del v[i]
        if not v:continue
        j=max((i for i in v if i>0),key=lambda i:abs(v[i]),default=None)
        if j is None or abs(sum(float(f/v[j])*w[i] for i,f in v.items()))>1.e-7:
            skipped+=1;continue
        index[j]=len(index)
        piv[j]={k:f/v[j]for k,f in v.items()}
    x=[F(str(h)).limit_denominator(10**13)for h in w]
    for j,v in reversed(list(piv.items())):x[j]=-sum(t*x[i]for i,t in v.items()if i!=j)
    print('tol',tol,'active',len(a),'pivots',len(piv),'free',len(x)-len(piv)-1,'inconsistent',skipped,flush=True)
    return x
def polish(rows,vec):
    import numpy as np
    from scipy.optimize import linprog
    import warnings
    from scipy.sparse import csr_matrix
    warnings.simplefilter('ignore')
    n=len(vec)
    A=np.zeros((len(rows),n))
    v=[F(str(t)) for t in vec]
    scale=10**9
    c=[]
    for i,row in enumerate(rows):
        c.append(float(sum(h*v[j]for j,h in row.items())*scale))
        for j,h in row.items():A[i,j]=h
    cost=np.zeros(n-1)
    cost[5-1]=-1;cost[1-1]=1.40193-.6+.021
    cost[2-1]=.6;cost[3-1]=-.021
    res=linprog(cost,A_ub=csr_matrix(-A[:,1:]),b_ub=c,bounds=(-2000,2000),method='highs-ds',
        options=dict(threads=1,presolve=False,dual_feasibility_tolerance=1.e-9,primal_feasibility_tolerance=1.e-9))
    print('bounded correction',res.success,res.message,flush=True)
    if not res.success:return vec
    return [1.,*(float(w+x/scale)for w,x in zip(vec[1:],res.x))]
def discover():
    from probe70 import work,ExactInput,vals
    z,m=high()
    path=next((work/'high').glob('*/rounds/live.json'))
    w=json.loads(path.read_bytes())
    for tag in rk.sides:
        s=ExactInput(m,vals(w,tag),1000)
        assert s.solve()is None
        for key in m.names[7:]:w[tag+'live/'+key]=s.answer[key]*w[tag+'V']
    vec=[w[i]for i in z.names]
    def dot(r):return sum(float(v)*vec[i]for i,v in r.items())
    def best(parts):return max(parts,key=lambda t:min(map(dot,t)))
    rows=list(z.rows)
    for parts in z.groups:rows.extend(best(parts))
    rows.extend({j:1}for j in range(1,len(vec)))
    print('float minimum',min(map(dot,rows)),flush=True)
    assert min(map(dot,rows))>-1.e-8
    vec=polish(rows,vec)
    for tol in (1.e-13,1.e-12,1.e-11,1.e-10):
        x=rational(rows,vec,tol)
        bad=[(float(d),i)for i,r in enumerate(rows)if(d:=sum(v*x[j]for j,v in r.items()))<0]
        if bad:
            print('violations',len(bad),sorted(bad)[:4])
            continue
        verify(z,x)
        raw=json.dumps(list(map(str,x)),separators=(',',':')).encode()
        with (folder/'blocked_high.json').open('xb')as f:f.write(raw)
        print('rational',len(raw),sha256(raw).hexdigest())
        return
    raise ArithmeticError('point not exact')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    if sys.argv[1:]==['discover']:discover()
    else:
        z,m=high()
        raw=(folder/'blocked_high.json').read_bytes()
        verify(z,list(map(F,json.loads(raw))))
        print('rational',len(raw),sha256(raw).hexdigest())
