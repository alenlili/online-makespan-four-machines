"""Check the online guard against the boundary adversaries and short prefixes."""
from five_shape import Guard,F,Shape
from test_five_shape import vertices,origin
from random import Random

def play(A,q):
    z=Shape(A,q)
    J,w,(x,Y,W)=z.realize(*z.direct(boundary=True),boundary=True)
    alg=Guard(A,q)
    i=alg.push(x);assert i in (1,2)
    y=Y[i]
    j=alg.push(y)
    rel=[k for k in range(4) if k!=i].index(j)
    r,e,last,b,c,s=W[2*i+rel]
    alg.push(r)
    h=alg.push(e)
    jobs=J+[x,y,r,e]
    four=[sum(p for p,k in zip(jobs,b+'0123',strict=True) if k==t)for t in '0123']
    if h!=3:
        assert max(alg.loads)==(1+q)*max(four)
        return 4
    alg.push(last)
    assert max(alg.loads)==(1+q)*last
    return 5

def test():
    q=F('.73284')
    steps=[play(origin(*v),q) for v in vertices(q)]
    rand=Random(412)
    count=0
    for x,y,z in vertices(q):
        for _ in range(120):
            r=1+F(rand.randint(0,60),10)
            A=origin(x*r,y*r,z*r)
            # The four old jobs alone realize these loads and all are safe.
            assert q*(A[0]+A[1])>=A[-1]
            rand.shuffle(A)
            g=Guard(A,q)
            S=sum(A);largest=max(A)
            for j in range(5):
                task=F(rand.randint(1,6000),1000)
                g.push(task)
                S+=task;largest=max(largest,task)
                # Old jobs fit three machines at price A[0]+A[1] after sorting.
                O=max(S/4,largest,sum(sorted(A)[:2])/2)
                if max(g.loads)>(1+q)*O:
                    from itertools import product
                    P=sorted(A+g.P,reverse=True)
                    bins=[F(0)]*4
                    def any_lower(t):
                        if t==len(P):return True
                        seen=set()
                        for h,L in enumerate(bins):
                            if L in seen or (1+q)*(L+P[t])>=max(g.loads):continue
                            seen.add(L)
                            bins[h]+=P[t]
                            if any_lower(t+1):return True
                            bins[h]-=P[t]
                        return False
                    assert not any_lower(0)
                count+=1
    print('boundary stopping depths',steps,'integer or rational prefix tests',count)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    test()
