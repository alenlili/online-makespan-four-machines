"""Strict inequality checks for the peak-b high branch on rank 0."""
from rank70 import *
def prod(rows,x):return [r.dot(x)for r in rows]
def selected(z,y):
    for j,group in enumerate(z.groups):
        if any(all(r.dot(y)>=0 for r in part)for part in group):continue
        raise AssertionError(('missing option',j,z.tags[j]))
def validate(z,x,keep,ix,y,weak,strict,base=True):
    assert len(y)==len(x)==len(z.names)and y[0]==1 and min(y)>=0 and max(y)<100
    selected(z,y)
    assert all(v>=0 for v in prod(weak,y))
    if base:
        assert all(ix[i]==j for i,j in keep.items()) and ix[105]==0
        assert z.tags[105]=='01/live/02/rank'
        hits=[i for i,part in enumerate(z.groups[105])if min(prod(part,y))>=0]
        assert hits==[0],hits
        assert all(any(h.dot(x)<0 and h.dot(y)<0 for h in alt) for alt in z.groups[105][1:])
        print('basic 104 normalized 105 hits',hits,'unchanged specified options',len(keep)-1)
    levels={k:min(prod(v,y))for k,v in strict.items()}
    assert min(levels.values())>0
    print('public',*[float(q)for q in y[:7]])
    print('variables, rows, groups, strict',len(y),len(z.rows),len(z.groups),sum(len(g)for g in strict.values()))
    for k in ('earliest','skip','denyH','Z4','caps','width Y','mean actual','mean alternative','boxes','event'):
        print(k,'count',len(strict[k]),'minimum',float(levels[k]))
    print('all strict',float(min(levels.values())))
    d=dict(zip(z.names,y,strict=True))
    H,m,b,c,g,Q,W=y[:7]
    print('U gaps',*[float(u/m)for u in (b-m,c-m,g-m,Q)])
    R=1+p.target;count=0
    means=[];weights=[];wins=[]
    for t in rk.sides:
        i,j=map(int,t[:2]);pre=t[0]+'/'
        left=[m,c,g]
        old=[b,left.pop(i),left.pop(j),left.pop()]
        assert d[pre+'E']==d[pre+'F']==0
        Z=[H-b,W,d[pre+'z'],d[t+'x4']]
        V,J,S,T=[d[t+k]for k in 'VJSW']
        assert sorted(a+l for a,l in zip(Z,old,strict=True))==[V,J,S,T]
        assert min(Z)==d[t+'z0'] and sum(sorted(Z)[:2])==d[t+'z01']
        u=t+'live/'
        decision=2*(J+d[u+'y1'])-V-S-2*d[u+'y21']
        assert decision
        win='10/' if decision>0 else '12/'
        wins.append(win)
        for a,k in zip('abcgQC','abcdQC'):assert d[t+a]==d[u+win+k]
        for i,j in permutations(range(3),2):
            key=str(i)+str(j)+'/'
            label=u+key
            Y=[d[u+'y1'],d[u+'y2'+str(i)],d[label+'y3']]
            A,B,C,G,M,P,U=[d[label+k]for k in 'abcdCQY']
            origins=[V,J,S]
            heights=[origins[k]+r for k,r in zip((i,j,3-i-j),Y,strict=True)]
            assert sorted(heights)==[A,B,C] and heights[2]<=B
            assert min(Y)==U and sum(sorted(Y)[:2])==P
            e=G-T
            assert e==R*M-A and e>max(Y) and min(Y)>0
            gap=M-(V+J+S+T+sum(Y)+e)/4
            assert gap>0 and gap*4==(3-p.target)*M-B-C-T
            q0,q1=sorted(Z)[:2]
            allow=[A-p.target*M,M-U-Q]
            assert min(allow)>q0 and max(allow)>q1
            if key==win:weights.append(gap)
            means.append(gap);count+=1
    assert count==6*len(rk.sides)
    print('actual',*wins,'positive mean gaps',*[float(a)for a in weights])
    assert min(means)*4==min(levels['mean actual'],levels['mean alternative'])
    print('smallest mean gap in',count,float(min(means)))
    return levels
def segment(z,x,ix,y):
    assert x[0]==1 and min(x)>=0 and max(x)<=100
    w,d=build(z,x,ix,normalize=False)
    assert all(h.dot(x)>=0 and h.dot(y)>=0 for h in w)
    assert all(h.dot(x)>=0 and h.dot(y)>=F(35,10**9) for g in d.values() for h in g)
    assert len(w)>2239 and sum(map(len,d.values()))==527
    e=d['earliest']
    assert len(e)==2 and set(e[0])<=set(range(7)) and e[0].dot(x)==0
    assert min(prod(e,y))>F('0.0000022485')
    assert min(prod(d['mean actual']+d['mean alternative'],y))==F(35,10**9)
    print('segment verified',len(w),'weak rows, min strict 35e-9 * theta, earliest > 2.2485e-6 * theta')
    print('zero at left',[(k,prod(g,x).count(0))for k,g in d.items()if min(prod(g,x))==0])
def calculate(z,x,ix,weak,strict):
    from stranded70 import repair
    import numpy as np
    rows=[h for g in strict.values()for h in g]
    r=lp(weak,rows,len(x))
    assert r.success and -r.fun>0
    w=[1.,*map(float,r.x[:-1])]
    print('max min search',-r.fun,flush=True)
    a0=p.at(z,'H')
    for lim in (F('0.000000035'),F('0.000000033'),F('0.000000025')):
        add=[h-lim*a0 for h in rows]
        system=weak+add+[{j:1}for j in range(1,len(x))]
        v=repair(system,w)
        if not v:continue
        for tol in (7.e-15,5.e-14,1.e-12):
            y=rational(system,v,tol)
            failures=[(float(q),j)for j,row in enumerate(system)if(q:=sum(w*y[k]for k,w in row.items()))<0]
            if not failures:return y
            print('failed',lim,tol,len(failures),sorted(failures)[:4],flush=True)
    raise ArithmeticError('no exact point')
def run(create):
    z,x,keep=load()
    ix=choose(z,x,keep)
    weak,strict=build(z,x,ix)
    file=lib/'interior4.gz'
    if create:
        values=calculate(z,x,ix,weak,strict)
        raw=gzip.compress(json.dumps(list(map(str,values)),separators=(',',':')).encode(),mtime=0)
    else:raw=file.read_bytes()
    values=list(map(F,json.loads(gzip.decompress(raw))))
    levels=validate(z,x,keep,ix,values,weak,strict)
    if not create:
        assert sha256(raw).hexdigest()=='3826a152cec9253e502e6697859dd99c0bc97fe6067fe75f5d8170c09a793ade'
    segment(z,x,ix,values)
    if create:
        with file.open('xb')as f:f.write(raw)
    print('bytes',len(raw),'sha256',sha256(raw).hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    run(sys.argv[1:]==['create'])
