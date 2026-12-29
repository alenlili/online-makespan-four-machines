"""Check all 3 x 2 continuation labels of Z and each of the six Y assignments."""
from middle70 import make,fixed,F,folder,gzip,json,sys,sha256,high,p
from itertools import product
tags=tuple(f'{i}{j}/'for i,j in product(range(3),range(2)))
def combined():
    m=make(tags)
    raw=gzip.decompress((folder/'joint36.gz').read_bytes())
    x=list(map(F,json.loads(raw)))
    assert len(x)==len(m.names)
    return m,x
def create():
    z,_=high()
    m=make()
    public=dict(zip(z.names,fixed(),strict=True))
    rest=dict(zip(m.names,map(F,json.loads(gzip.decompress((folder/'middle_high.gz').read_bytes()))),strict=True))
    assert set(public)&set(rest)==set(z.names[:7]) and all(public[key]==rest[key]for key in z.names[:7])
    public.update(rest)
    names=make(tags).names
    assert set(names)==set(public)
    raw=json.dumps([str(public[key])for key in names],separators=(',',':')).encode()
    with (folder/'joint36.gz').open('xb')as f:f.write(gzip.compress(raw,mtime=0))
def check():
    z,x=combined()
    assert len(x)==406 and len(z.rows)==3351 and len(z.groups)==280
    assert x[0]==1 and min(x)>=0 and max(x)<100
    val=lambda r:sum(v*x[i] for i,v in r.items())
    assert all(val(h)>=0 for h in z.rows)
    assert all(any(all(val(h)>=0 for h in part)for part in b)for b in z.groups)
    w=dict(zip(z.names,x,strict=True))
    H,m,b,c,g,Q,y=x[:7]
    assert m==b and c-b==m/200000 and F('.135')*H<m<F('.145')*H and F('1.054')*m<g<F('.17')*H
    e=Q-F('1.40193')*m-F('.6')*(b-m)+F('.021')*(c-m)
    assert F(4494,10**11)*m<e<F(4495,10**11)*m and F('1.0573575')*m<g<F('1.0573576')*m
    assert F('1.40192993994')*m<Q<F('1.40192993995')*m
    chosen=[];counts=[];tight=[]
    for i in range(3):
        pre=str(i)+'/'
        low=[m,c,g]
        J=y+low.pop(i)
        assert w[pre+'E']==w[pre+'F']==0
        assert max(H,J)<p.gamma*min(H,J)
        slack=max(A*min(H,J)-C*abs(H-J)for A,C in p.curves)-low[1]+low[0]
        assert slack>F('0.0000000198')
        for j in range(2):
            t=str(i)+str(j)+'/'
            u=t+'live/'
            V,L,S,T=[w[t+k]for k in 'VJSW']
            Z=[H-b,y,w[pre+'z'],w[t+'x4']]
            assert sorted((H,J,Z[2]+low[j],Z[3]+low[1-j]))==[V,L,S,T]
            assert min(Z)==w[t+'z0'] and sum(sorted(Z)[:2])==w[t+'z01']
            r,h=w[u+'y1'],w[u+'y21']
            diff=2*(L+r)-V-S-2*h
            k='10/'if diff>=0 else '12/'
            assert diff!=0 or V==S
            chosen.append(k)
            for f,d in zip('abcgQC','abcdQC',strict=True):assert w[t+f]==w[u+k+d]
            here=0
            for a0,b0 in product(range(3),repeat=2):
                if a0==b0:continue
                B=u+str(a0)+str(b0)+'/'
                lengths=(r,w[u+'y2'+str(a0)],w[B+'y3'])
                origins=(V,L,S)
                hh=sorted(origins[arg]+q for arg,q in zip((a0,b0,3-a0-b0),lengths,strict=True))
                assert hh==[w[B+k]for k in 'abc']
                assert min(lengths)==w[B+'Y'] and sum(sorted(lengths)[:2])==w[B+'Q']
                a,b1,c1,d,Q1=[w[B+k]for k in 'abcdQ']
                lines,bare,tilt,coarse,gain=p.blocks(a,b1,c1,d,Q1)
                if min(coarse+[bare]+[r+max(0,tilt)if j0 in (1,3,6)else r for j0,r in enumerate(lines)])<0:
                    more=p.more(a,b1,c1,d,Q1)
                    assert min(more)>=0
                    if not more[-1]:tight.append(B)
                    here+=1
            counts.append(here)
    print('simultaneous Z and Y choices',len(tags),36,'linked',chosen)
    print('exact variables',len(x),'nonnegative rows',len(z.rows),'disjunctions',len(z.groups))
    print('H only by Z path',counts,'tight declining lines',len(tight))
    print('public',*map(float,x[:7]))
    print('offset over m',float(e/m),'width gap over m',float((c-b)/m))
    print('sha256',sha256((folder/'joint36.gz').read_bytes()).hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    if sys.argv[1:]==['create']:create()
    check()
