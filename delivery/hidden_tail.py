"""Check two forced and incompatible replies using only integer histories."""
from fractions import Fraction as F

lower=F(867331092258347073,500526204015470132)-1
upper=F(3465681457,2000000000)-1
def parameters(m,b,suffix=0):
    Q=12*m+1;K=F(Q,4);E=F(Q,3)
    N=(3*Q+b)//4;a=N-3*b;x=Q-N
    t=F(1,16);q=F(3*b,Q);v=q-F(1,25*Q);R=1+q;r=1+v
    assert Q>=401 and b%4==1 and F('.72')<=q<=F('.74')
    assert a>=suffix+7 and a<b and 4*N==3*Q+b
    assert 3*a<v*N and x<=3*m and a+x>b
    assert N-1+x==12*m and b+x==R*K and b==q*E
    assert 4*(b+x-t)<r*(Q-t) and 3*b<v*(Q+t)
    assert b<v*(E+F(1,6)-t)
    assert b+x<r*(K+F(1,12)-t) and b+x+t<r*(K+F(1,12))
    return N,a,x,Q,v,q

def make_witness(m,b,suffix):
    N,a,x,Q,v,q=parameters(m,b,suffix)
    h=a-1-suffix
    schedule=list(range(4))*h+[1,2,3]*(b-a+1)+[0]*4+list(range(4))*suffix
    prefix=4*h+3*(b-a+1)
    def build(t):
        jobs=[12]*prefix+t+[12]*(4*suffix)
        assert len(jobs)==len(schedule)==N+3
        loads=[0]*4;total=0
        for k,j in enumerate(schedule):
            total+=jobs[k]
            loads[j]+=jobs[k]
            assert max(loads)<=F(8,5)*max(F(total,4),12)
        assert loads==[12*a]+[12*b]*3 and total==12*N
        return jobs
    X,Y=build([3]*4),build([2,2,4,4])
    assert sorted(X,reverse=True)[:N-1]==sorted(Y,reverse=True)[:N-1]
    assert X[-4*suffix:]==Y[-4*suffix:]
    X0=12*x
    assert 4*(12*b+X0)==(1+q)*12*Q
    # old units and x fill the integer parts, even when the omitted job is a quarter
    for n,items,new in [(4,[3,3,3,3],0),(3,[4,4,4],4*Q),(3,[3,3,3],4*Q)]:
        per=12*m//n
        counts=[per-x]+[per]*(n-1)
        assert min(counts)>=0 and sum(counts)==N-1
        loads=[n1*12+j+(X0 if g==0 else 0)for g,(n1,j) in enumerate(zip(counts,items))]
        assert max(loads)<=12*F(Q,n)
        if new:assert 12*b+new==(1+q)*new
    return len(X),[12*a]+[12*b]*3,X0,4*Q,1+v,1+q

def rational_instance(x,k):
    p,r=x.numerator,x.denominator
    assert r>=408 and lower<=x<=upper
    g=(3*r-p-1)%12+1
    m=((3*r-p-g)//12*pow(p,-1,r))%r
    m+=max(0,(2*k+100-m+r-1)//r)*r
    Q=12*m+1
    b=(p*Q+g)//(3*r)
    assert 3*r*b==p*Q+g
    N,a,z,Q,v,q=parameters(m,b,k)
    assert v<=x<q and N>k
    return Q,N,b

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    m=295;b=865
    example=make_witness(m,b,270)
    assert example[-2]<1+lower<1+upper<example[-1]
    print('prefix length, loads, next, final, safe, failure',example)
    assert F(96,131)<lower<upper<F(203,277)
    assert 203*131-96*277==1 and 131+277==408
    for theta in (lower,F(395,539),upper):
        print(theta,'examples Q,N,b',*[rational_instance(theta,k)for k in (10**4,10**12)])
    count=0
    for m in range(80,196):
        Q=12*m+1
        for b in range(1,Q//4+1,4):
            if F('.72')<=F(3*b,Q)<=F('.74'):
                parameters(m,b)
                count+=1
    print('additional parameter checks',count)
