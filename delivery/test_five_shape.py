"""Standard-library tests for the sharp five-arrival profile theorem."""
from five_shape import Shape,constants,limiting_first,F
from itertools import product
from random import Random
from math import lcm

def score(q,A,result):
    t,Y=result
    M=Shape(A,q)
    J,w,(_,_,data)=M.realize(t,Y)
    R=1+q
    d=A[-1]
    assert 2*min(J[:4])*q>d
    B=[0]*4
    for p,b in zip(J,w,strict=True):
        B[int(b)]+=p
        assert max(B)<=R*J[0]
    assert B==A
    def fill(w):
        return [sum(v for v,b in zip(J,w,strict=True)if b==j)for j in '0123']
    for k,(r,e,z,b,c,s) in enumerate(data):
        i,j=divmod(k,2)
        H=A.copy()
        m=min(H.pop(i)+t,H.pop(j)+Y[i])
        assert H[0]+r==m and A[0]+e>m
        Q=[t,Y[i],r]
        assert max(Q)<F('2.17')*d
        C=fill(b)
        assert R*max(a+p for a,p in zip(C,Q+[e]))<m+e
        C=fill(c)
        assert max(C[0]+sum(Q)-Q[s],C[1]+Q[s],C[2]+e)==z
        assert q*z<m
        assert R*3*d<2*m-d
        assert M.unsafe_at(i,j,t,Y[i],(fill(b),tuple(a for a in range(3) if a!=s),fill(c)[:3]))
    return len(J)

def vertices(q):
    L,U,p,s,l,H,gap,beta=constants(q)
    K=1/(p-s)
    E=1-L/U
    A=(1+beta)/(2*beta)
    B=1/(2*beta)
    C=(1+U/2+K)/U
    D=(l/(1-l*l)+K)/U
    assert E==gap/(2*beta) and A<C and B>D
    return ((E,0,0),(0,E/C,0),(0,0,E/B),(0,E*(B-D)/(B*C-D*A),E*(C-A)/(B*C-D*A)))

def origin(x,y,z,scale=F(1)):
    return [scale*r for r in (1-x-y-z,1-x-y,1-x,1)]

def brute(q,A):
    m=Shape(A,q)
    direct=m.direct()
    intervals=m.profiles()[1]
    assert bool(intervals)==bool(direct),(A,intervals,m.faces())
    if not direct:return 0
    t,Y=direct
    assert any(a<t<b for a,b in intervals)
    return score(q,A,direct)

def check():
    rand=Random(731955)
    total=ok=used=0
    for q in [F('.7328'),F('.73284'),F('.733'),F('0.7328407285'),F(3541162612440676109,2043561781509725425)-1]:
        *_,gap,beta=constants(q)
        for x,y,z in vertices(q):
            for k in [F(1),1-F(1,10**18),1+F(1,10**18)]:
                A=origin(k*x,k*y,k*z,F(17,11))
                cnt=brute(q,A)
                assert bool(cnt)==(k<1)
                total+=1;ok+=int(bool(cnt));used=max(used,cnt)
        for _ in range(18):
            A=origin(*(F(rand.randint(0,5000),10**6) for i in range(3)),scale=F(rand.randint(1,90),7))
            cnt=brute(q,A)
            total+=1;ok+=int(bool(cnt));used=max(used,cnt)
        for r in [F(0),F(1,2),1-F(1,10**25)]:
            A=origin(0,0,r*gap)
            used=max(used,score(q,A,limiting_first(q,r*gap)))
        print('q',q,'max spread supremum',gap,'d/a supremum',1/(1-gap),flush=True)
    print('profiles',total,'realizable',ok,'additional sharp-family samples',15,'largest history',used)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    check()
