"""Joint high feasible even after six Y paths, actual linkage, strict early comparisons."""
from blocked70 import *
def evaluate(z,x,show=True):
    v=dict(zip(z.names,x,strict=True))
    H,m,b,c,g,Q,y=x[:7]
    assert 0<F('.135')*H<=m<=F('.145')*H and g<F('.17')*H
    assert m==b and c-b==m/200000 and g>F('1.054')*m
    e=Q-F('1.40193')*m-F('.6')*(b-m)+F('.021')*(c-m)
    assert F(4494,10**11)*m<e<F(4495,10**11)*m and g<F('1.057469')*m
    print('critical offset/m',float(e/m),'D/m',float(g/m-1),'C/m',float(c/m-1))
    chosen=[]
    for t in rk.sides:
        u=t+'live/'
        a,j,s,w=[v[t+i]for i in 'VJSW']
        r,h=v[u+'y1'],v[u+'y21']
        X=j+r
        key='10/'if 2*X>=a+s+2*h else '12/'
        assert 2*X!=a+s+2*h
        chosen.append(key)
        for i,k in zip('abcgQC','abcdQC'):
            assert v[t+i]==v[u+key+k]
        for k in jt.height.read():
            i,l=map(int,k)
            order=[a,j,s]
            sizes=[r,v[u+'y2'+k[0]],v[u+k+'/y3']]
            ht=sorted(order[t0]+p0 for t0,p0 in zip((i,l,3-i-l),sizes,strict=True))
            assert ht==[v[u+k+'/'+name]for name in 'abc']
            assert min(sizes)==v[u+k+'/Y'] and sum(sorted(sizes)[:2])==v[u+k+'/Q']
    print('linked actual',chosen,'rank, minimum and pair on all 24 branches')
    assert chosen==['12/','10/','12/','12/']
    def dot(h):return sum(v*x[i] for i,v in h.items())
    assert len(x)==len(z.names) and x[0]==1 and min(x)>=0 and max(x)<=100
    assert min(map(dot,z.rows))>=0
    assert all(max(min(map(dot,u))for u in group)>=0 for group in z.groups)
    print('verified',len(x),'variables',len(z.rows),'rows',len(z.groups),'disjunctions')
def main(update):
    path=folder/'blocked_high.json'
    z,_=high()
    raw=path.read_bytes()
    x=list(map(F,json.loads(raw)))
    if update:
        assert sha256(raw).hexdigest()=='e4cb43dba7fcc3702e65bec8a14e998857153d290e4c86a27b654ad89b2620df'
        d=dict(zip(z.names,x))
        for tag in rk.sides:
            u=tag+'live/'
            h=d[tag+'J']+d[u+'y1']
            key='10/'if 2*h>=d[tag+'V']+d[tag+'S']+2*d[u+'y21'] else '12/'
            for i,j in zip('abcgQC','abcdQC'):x[z.names.index(tag+i)]=d[u+key+j]
        raw=json.dumps(list(map(str,x)),separators=(',',':')).encode()
    else:
        raw=gzip.decompress((folder/'strong_high.gz').read_bytes())
        x=list(map(F,json.loads(raw)))
    evaluate(z,x)
    print('raw sha256',sha256(raw).hexdigest())
    if update:
        with (folder/'strong_high.gz').open('xb')as f:f.write(gzip.compress(raw,mtime=0))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    main(sys.argv[1:]==['create'])
