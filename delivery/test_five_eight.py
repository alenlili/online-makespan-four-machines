"""Eight-job projection, explicit schedules and three distinct equality faces."""
from five_eight import Eight,GuardEight,F,constants,integers,project2
from five_projection import interval,eliminate
from random import Random

def replay(model,solution,closed=False):
    t,Y=solution
    A=model.loads
    J,w,(_,_,W)=model.realize(t,Y,closed)
    q=model.q
    assert len(W)==6 and sorted(J)[-8:]==model.Y+model.X
    V=[0]*4
    for x,b in zip(J,w,strict=True):
        V[int(b)]+=x
        assert max(V)<(1+q)*max(model.X)
    assert V==A
    def score(w,V):
        V=list(V)
        for a,k in zip(J,w,strict=True):V[int(k)]+=a
        return max(V)
    for n,(r,e,z,b,c,s) in enumerate(W):
        i,j=divmod(n,2)
        m,third=model.sizes(i,j,t,Y[i])
        assert r==third and A[0]+e>m and 2*m-A[-1]>3*A[-1]*(1+q)
        P=[t,Y[i],r]
        assert score(c,[sum(P)-P[s],P[s],e])==z
        v=min(m-q*z,m+e-(1+q)*score(b,P+[e]))
        assert v>=0 and (closed or v>0)
    if closed:
        g=GuardEight(A,q,model.X,model.Y)
        i=g.push(t)
        second=g.push(Y[i])
        j=[x for x in range(4)if x!=i].index(second)
        r,e,z,b,c,s=W[2*i+j]
        g.push(r)
        if g.push(e)!=3:
            assert max(g.loads)==(1+q)*score(b,[t,Y[i],r,e])
        else:
            g.push(z)
            assert max(g.loads)==(1+q)*z
    return len(J)

def probe(g):
    # Compare the specialized integer projection with the general affine one.
    count=0
    for i in range(3):
        for j in range(2):
            for pair in [(0,1),(0,2),(1,2)]:
                for I in range(2):
                    for pos in range(3):
                        w=g.compact(i,j,pair,I,pos)
                        assert project2(integers(w))==interval(eliminate(w))
                        count+=1
    return count

def main():
    strict=eq=negative=elim=maxlen=0
    for q in map(F,['.7328','.73284','.7328407285','.733']):
        U=constants(q)[1]
        I=q*(7-8*q)/((2*q-1)*(3-q))
        Z=((3-3*q-q*q)*U+q*q)/(q*(1+q))
        T=U/2
        print('q',q,'thresholds',I,Z,T)
        for x,Q,coord in [(I,F('.21'),0),(F('.76'),Z-F('.76'),1),
                          (F('.786'),(T-F('.786'))/q-F('.786'),1)]:
            assert [I-x,Z-x-Q,T-x-q*(x+Q)].count(0)==1
            for k in (-1,0,1):
                u=x+(coord==0)*F(k,10**18)
                y=(Q+(coord==1)*F(k,10**18))/2
                g=Eight([1]*4,q,[u,u,F('.799'),F('.80')],[y,y,F('.165'),F('.17')])
                ans=g.choose()
                assert bool(ans)==bool(g.equal())==(k<0)
                if k<0:
                    strict+=1
                    maxlen=max(maxlen,replay(g,ans),replay(g,g.equal()))
                elif not k:
                    eq+=1
                    maxlen=max(maxlen,replay(g,g.equal(True),True))
                else:
                    negative+=1
                    assert not g.equal(True)
        elim+=probe(g)
    A=[473353481013074936,477605791297721791,477605815423205745,477744720674023516]
    X=[372928162289103337,371965821126676189,377540293016447960,377401267871141540]
    Y=[70189367232477761,70322696751938111,70549179473270807,76142718792562766]
    g=Eight(A,'.7328407285',X,Y)
    elim+=probe(g)
    sol=g.choose()
    print('mk55a / 4314 top eight and loads, q=.7328407285, t =',sol[0])
    maxlen=max(maxlen,replay(g,sol))
    strict+=1
    rng=Random(3206912)
    first=second=0
    for k in range(10):
        A=[1]+[F(rng.randint(988,1000),1000)for i in range(3)]
        x=F(rng.randint(7600,7920),10000)
        X=[x,x+F('.002'),F('.797'),F('.80')]
        y=F(rng.randint(1400,1550),10000)
        Y=[y,y+F('.001'),F('.162'),F('.17')]
        g=Eight(A,q,X,Y)
        sol=g.choose()
        if sol:
            maxlen=max(maxlen,replay(g,sol))
            strict+=1
        else:
            negative+=1
            guard=GuardEight(A,q,X,Y)
            pieces=[p for L in guard.regions for ab in L for p in ab]
            for t in set(pieces+[F(1),F('2.138'),F('2.15'),F(10)]):
                i=guard.first(t)
                first+=1
                guard.i=i;guard.P=[t]
                for y in [F(1),F('2.137'),F('2.149'),F(10)]:
                    assert not g.slots(i,guard.second(y),t,y)
                    second+=1
    print('strict',strict,'boundary',eq,'infeasible',negative,'longest history',maxlen)
    print('independent projection comparisons',elim,'first choices',first,'second choices',second)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    main()
