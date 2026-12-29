"""Test the unused middle Z2 reply with the actual linked Y witness in both Z3 paths."""
from blocked70 import *
from direct_rows71 import insert
def make(tags=('10/','11/'),extra=False):
    enable()
    old=rk.sides
    rk.sides=tags
    try:
        z=rk.rank_model(mode='near_high')
        H,m,b,c,g,Q,y=[p.at(z,i)for i in z.names[:7]]
        z.rows[-2]=rk.roof*m-c+b
        for t in tags:
            V,J,S,A,B,C,L=[p.at(z,t+k)for k in ('V','J','S','a','b','c','Q')]
            D=L-2*A+J+S
            z.ge(2*(C-A)-S+V,2*D-J+V)
            z.group(t+'first pair',[[2*D-S+V],[L-A-B+V+S]])
        rk.a.complete(z,tags)
        for t in tags:jt.strengthen(z,t,p)
        hull.ev.attach(z,p,tags,'g')
    finally:rk.sides=old
    k=six()
    for t in tags:
        cols=insert(z,t,k,rk.a,p)
        u=lambda key:cols[k.names.index(key)]
        a,j,s=[p.at(z,t+i) for i in 'VJS']
        X=j+u('y1')
        ys=u('y21')
        cases=[]
        for sign,pre in [(1,'10/'),(-1,'12/')]:
            br=[sign*(2*X-a-s-2*ys)]
            for q,r in zip('abcgQC','abcdQC'):
                row=u(pre+r)-p.at(z,t+q)
                br.extend((row,-row))
            cases.append(br)
            if sign==1:cases.append([a-s,*br[1:]])
        z.group(t+'normal',cases)
    return z
def fixed():
    data=gzip.decompress((folder/'strong_high.gz').read_bytes())
    return list(map(F,json.loads(data)))
def find():
    from probe70 import ExactInput,work
    z=make()
    u=fixed()[:7]
    s=ExactInput(z,u,5000)
    try:t=s.solve()
    except ArithmeticError:
        s.options['presolve']=True
        t=s.solve()
    if t is not None:
        rows=p.projection(z,t)
        print('separated',len(rows),s.steps,float(max(r.dot(u)for r in rows)))
        with (work/'middle_cut70.json').open('x') as f:json.dump(t,f)
        return
    print('open',s.steps,len(z.names),flush=True)
    w=[s.answer[k]for k in z.names]
    with (work/'mid_relax70.json').open('x')as f:json.dump(w,f)
    r=list(z.rows)
    dot=lambda row:sum(w[i]*float(v)for i,v in row.items())
    for g in z.groups:r.extend(max(g,key=lambda a:min(map(dot,a))))
    n=len(z.names)
    r.extend({j:1}for j in range(1,n))
    for i,v in enumerate(u[1:],1):r.extend(({0:-v,i:1},{0:v,i:-1}))
    w=polish(r,w)
    for tol in (1.e-13,1.e-12,1.e-11,1.e-10):
        v=rational(r,w,tol)
        if v[:7]!=u:continue
        if any(sum(h*v[j]for j,h in row.items())<0 for row in r):continue
        verify(z,v)
        with (folder/'middle_high.gz').open('xb')as f:f.write(gzip.compress(json.dumps(list(map(str,v)),separators=(',',':')).encode(),mtime=0))
        return
    print('not recovered')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    if sys.argv[1:]==['find']:find()
    else:
        z=make()
        x=list(map(F,json.loads(gzip.decompress((folder/'middle_high.gz').read_bytes()))))
        assert x[:7]==fixed()[:7]
        verify(z,x)
