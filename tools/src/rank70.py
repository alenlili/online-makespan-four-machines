"""Rank-0 alternative of 01/live/02 under peak b. Exact constraints and discovery separated."""
from stranded70 import nh,make,high,rk,p,folder,sha256,json,gzip,F,sys,rational
from itertools import permutations
from collections import defaultdict,Counter
lib=folder/'peakb'
seed=lib/'point4.gz'
proof=lib/'core4_min.gz'
def load():
    nh.enable('b')
    z=make(rk.sides)
    basic,_=high()
    assert z.names==basic.names and z.rows==basic.rows
    raw=seed.read_bytes()
    assert sha256(raw).hexdigest()=='de8443ba626460f29792e3ab31fae86f46b7414ddecbbcf0aa9e2f1cf939dda9'
    x=list(map(F,json.loads(gzip.decompress(raw))))
    buf=proof.read_bytes()
    assert sha256(buf).hexdigest()=='9346b76abaf5b5072e23bcd594796805970e6319fd9e1bfd3ba339374abc45ec'
    fix=dict(json.loads(gzip.decompress(buf))[0])
    assert len(fix)==51 and fix[104]==2 and basic.tags[104]=='01/live/02/rank'
    diff=[i for i,a in fix.items()if min(h.dot(x)for h in basic.groups[i][a])<0]
    assert diff==[104]
    fix[104]=0
    keep={};n=0
    for j,(key,g)in enumerate(zip(z.tags,z.groups,strict=True)):
        if key.endswith('/normal'):continue
        assert basic.tags[n]==key and basic.groups[n]==g
        if n in fix:keep[j]=fix[n]
        n+=1
    assert n==185 and keep[105]==0 and z.tags[105]==basic.tags[104]
    return z,x,keep
def choose(z,x,keep):
    selection=[]
    for i,b in enumerate(z.groups):
        scores=[min(r.dot(x)for r in alt)for alt in b]
        idx=keep.get(i,max(range(len(scores)),key=scores.__getitem__))
        assert scores[idx]>=0,(i,z.tags[i])
        selection.append(idx)
    return selection
def build(z,x,ix,normalize=True):
    weak=list(z.rows)
    strict=defaultdict(list)
    strong={'earliest','denyH','width','two bounds','pairU','skip'}
    for tag,grp,choice in zip(z.tags,z.groups,ix,strict=True):
        part=grp[choice]
        weak.extend(part)
        if tag in strong or tag.endswith('/cm'):strict[tag].extend(part)
        if tag.endswith('/tilt'):strict['event'].extend(part)
    def at(key):return p.at(z,key)
    def eq(a,b=0):
        if b==0:weak.extend([a,-a])
        else:weak.extend([a-b,b-a])
    def order(jobs,coords):
        jj=sorted(jobs,key=lambda f:f.dot(x))
        for u,v in zip(jj,coords,strict=True):eq(u,v)
    H,a,b,c,g,Q,y=[at(k)for k in z.names[:7]]
    strict['U']=[a-F('.135')*H,F('.145')*H-a,F('.17')*H-g,g-F('1.054')*a,
                 c-b-F('.000005')*a,F('.00128')*a-c+b]
    for i in range(3):
        rest=[a,c,g];J=rest.pop(i)+y
        strict['Z widths'] += [p.gamma*H-J,p.gamma*J-H]
    for t in rk.sides:
        i,j=map(int,t[:2])
        pre=t[0]+'/'
        eq(at(pre+'E'));eq(at(pre+'F'))
        rest=[a,c,g]
        old=[b,rest.pop(i),rest.pop(j),rest[0]]
        jobs=[H-b,y,at(pre+'z'),at(t+'x4')]
        hs=[u+r for u,r in zip(old,jobs,strict=True)]
        V,J,S,T=[at(t+k)for k in 'VJSW']
        order(hs,[V,J,S,T])
        strict['Z4'] += [h+jobs[-1]-(1+p.target)*T for h in hs[:3]]
        u=t+'live/'
        L=at(u+'y1');r=at(u+'y21')
        d=2*(J+L)-2*r-V-S
        strict['farther'].append(d if d.dot(x)>0 else -d)
        strict['width Y'] += [p.r*V-J+V-p.W[1]*(S-J)-p.W[2]*(T-S),T-F('.29755')*(J+L)]
        small=at(t+'z0');second=at(t+'z01')-small
        strict['caps'] += [p.value(c0,(V,J,S,T))-Q-small-mu*second for mu,c0 in zip(p.kinds,p.caps,strict=True)]
        for i,j in permutations(range(3),2):
            path=u+str(i)+str(j)+'/'
            a0,b0,c0,g0,P,M,Y=[at(path+k)for k in 'abcdQCY']
            e=(1+p.target)*M-a0
            weak.append(g0-T-e)
            if normalize:eq(g0-T,e)
            sizes=[L,at(u+'y2'+str(i)),at(path+'y3')]
            label='mean actual'if (i==1 and j==(0 if d.dot(x)>0 else 2)) else 'mean alternative'
            strict[label].append((3-p.target)*M-b0-c0-T)
            strict['largest'] += [e-v for v in sizes]
            A=a0-p.target*M;B=M-Y-Q
            strict['boxes'] += [A-small,B-small,(A if (A-B).dot(x)>=0 else B)-second]
            lines,bare,tilt,coarse,gain=p.blocks(a0,b0,c0,g0,P)
            strict['delta'] += [gain-b0+a0,F('.002049')*a0-gain]
            strict['coarse'] += [F('1.0024')*a0-c0,g0-F('1.055')*a0,F('1.0585')*a0-g0]
    return weak,strict
def classify(value):
    return {'minor':('earliest','skip','denyH'),'actual':('earliest','skip','denyH','mean actual'),
            'means':('earliest','skip','denyH','mean actual','mean alternative'),
            'full':tuple(value)}
def checkseed():
    z,x,keep=load()
    ix=choose(z,x,keep)
    rows,d=build(z,x,ix)
    assert all(f.dot(x)>=0 for f in z.rows)
    print('crosswalk',len(keep),'index',105,'basic',104,'variant',ix[105])
    print('M=ceiling required in new domain only, initial failing signed relations',sum(h.dot(x)<0 for h in rows))
    for key,g in d.items():
        a=[h.dot(x)for h in g]
        print(key,len(a),sum(h==0 for h in a),float(min(a)))
    assert d['earliest'][0].dot(x)==0 and min(h.dot(x)for h in d['mean actual'])==0
def lp(rows,strict,n):
    import numpy as np,warnings
    from scipy.sparse import csr_matrix
    from scipy.optimize import linprog
    warnings.simplefilter('ignore')
    R=rows+strict
    A=np.zeros((len(R),n+1))
    for i,r in enumerate(R):
        for j,c in r.items():A[i,j]=-c
    A[len(rows):,-1]=1
    c=np.zeros(n);c[-1]=-1
    sol=linprog(c,A_ub=csr_matrix(A[:,1:]),b_ub=-A[:,0],bounds=[(0,100)]*(n-1)+[(None,None)],method='highs-ds',
                options=dict(threads=1,presolve=False,primal_feasibility_tolerance=1.e-10,dual_feasibility_tolerance=1.e-10))
    return sol
def scan():
    z,x,keep=load()
    ix=choose(z,x,keep)
    weak,strict=build(z,x,ix)
    for name,ks in classify(strict).items():
        req=[h for k in ks for h in strict[k]]
        other=[h for k in strict if k not in ks for h in strict[k]]
        r=lp(weak+other,req,len(x))
        print(name,r.success,-r.fun if r.success else r.message,flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    checkseed()
    if sys.argv[1:]==['scan']:scan()
