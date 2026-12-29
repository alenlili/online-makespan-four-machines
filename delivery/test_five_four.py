"""Cross-check explicit four-job faces and the six independent projections."""
from five_four import Four,GuardFour,F,constants
from test_five_shape import origin,vertices
from random import Random

def check(g,closed=False):
    A=g.loads;q=g.q
    t,Y=g.direct(closed)
    J,w,(_,_,W)=g.realize(t,Y,closed)
    assert len(J)<=38 and sorted(J)[-4:]==g.X
    B=[0]*4
    for a,k in zip(J,w,strict=True):
        B[int(k)]+=a
        assert max(B)<=(1+q)*g.X[0]
    assert B==A
    for o,(r,e,z,b,c,s) in enumerate(W):
        i,j=divmod(o,2)
        y=Y[i]
        m,r1=g.sizes(i,j,t,y)
        assert r1==r and A[0]+e>m and 3*A[-1]*(1+q)<2*m-A[-1]
        def pack(w,V):
            C=V.copy()
            for a,k in zip(J,w,strict=True):C[int(k)]+=a
            return max(C)
        P=[t,y,r]
        assert pack(c,[sum(P)-P[s],P[s],e])==z
        e4=m+e-(1+q)*pack(b,P+[e])
        assert min(e4,m-q*z)>=0
        if not closed:assert min(e4,m-q*z)>0
    if closed:
        rule=GuardFour(A,q,g.X)
        i=rule.push(t)
        physical=rule.push(Y[i])
        j=[x for x in range(4)if x!=i].index(physical)
        r,e,z,b,c,s=W[2*i+j]
        rule.push(r)
        if rule.push(e)==3:
            rule.push(z)
            assert max(rule.loads)==(1+q)*z
        else:assert max(rule.loads)==(1+q)*pack(b,[t,Y[i],r,e])
    return len(J)

def critical(A,q):
    u=Four(A,q,[F('.7')]*4)
    L,_,p,s,l,*_=constants(q)
    f=[]
    a,b,c,d=u.loads
    for x in (F(0),F(1)):
        g=Four(A,q,[F('.7')]*4)
        g.rails[1]=1+3*l,d+(3-q)*x/q
        terms=[]
        for m,h in ((c-a,b),(c-b,a)):
            for p,r in g.rails:
                for w,z in g.rails:
                    t=(m+r+z/w)/(p-1/w)-h
                    for k,v in g.rails:terms.append(a+b+l*(t+b)-(t+b+v)/k)
                    terms.append(b+c+l*(a+c)-(1-l*l)*(t+c))
        f.append(terms)
    assert min(f[0])>0
    return min(u/(u-v)for u,v in zip(*f)if u>v)

def test():
    rand=Random(6812)
    num=0;yes=0;eq=0;maxlen=0
    for q in [F('.7328'),F('.73284'),F('.7328407285'),F('.733')]:
        count=0
        for A in [origin(0,0,F(1,100)),origin(0,F(1,500),F(1,200))]:
            m=Four(A,q,[F('.8')]*4)
            t=m.t0
            assert m.first(t)==0
            for y in [F(2),F('2.144'),F('2.15'),F('2.16'),F(3)]:
                assert m.second(0,t,y) in (0,1)
        for A in [origin(0,0,0)]+[origin(x*F(9,10),y*F(9,10),z*F(9,10)) for x,y,z in vertices(q)]:
            rho=critical(A,q)
            for r in (rho-F(1,10**15),rho,rho+F(1,10**15)):
                m=Four(A,q,[r,F('.80'),F('.823'),F('.85')])
                feasible=bool(m.profiles()[1])
                assert feasible==(min(m.faces())>0)==(r<rho)
                num+=1;yes+=int(feasible)
                if feasible or r==rho:maxlen=max(maxlen,check(m,r==rho))
                if r==rho:eq+=1
            count+=1
        for _ in range(14):
            A=origin(*(F(rand.randint(1,4100),10**6)for i in range(3)))
            x=F(rand.randint(77500,79300),100000)
            m=Four(A,q,[x,F('.81'),F('.83'),F('.84')])
            feasible=bool(m.profiles()[1])
            assert feasible==(min(m.faces())>0)
            num+=1;yes+=int(feasible)
            if feasible:maxlen=max(maxlen,check(m))
        z=critical([1]*4,q)
        assert z==q*(7-8*q)/((2*q-1)*(3-q))
        print('q',q,'threshold at equal loads',z,'~',float(z))
    print('cases',num,'strict',yes,'boundary',eq,'longest',maxlen)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    test()
