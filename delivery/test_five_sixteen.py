"""Check constants, actual six-reply packings and the mk55a terminal data."""
import gzip,json,hashlib
from pathlib import Path
from collections import Counter
from five_sixteen import Sixteen,F,certify,check

def test_constants():
    q=F('.732838');R=1+q
    L=4*q/(9-11*q);U=2*q/(2*q-1)
    w=U/L-1;l=1/q-1
    d0=(1-(1-q)*U)/(3-q)
    assert d0>F('.07018')
    assert d0-(2-q)*w/(3-q)>F('.06570')
    assert 2*d0-(1-q)*w/(3-q)>F('.13940')
    assert (3-q)*(1-l)<2
    assert 2-(1-l)*L<3*F('.00614')
    assert 1+(3-2/q)*L>F('1.8458')
    for k,v in enumerate(('1.8667','1.8587','1.8506')):
        ub=(2-k*F('.00614'))/(1-l)
        assert ub/q-((3*R-4)*ub+R)/(4-R)<F(v)

def replay(A,B):
    q=F('.7328407285')
    m=Sixteen(A,q,B[:4],B[4:8],B[8:12],B[12:])
    t,Y=m.choose()
    J,online,(_,_,W)=m.realize(t,Y)
    def fill(block,word):
        arr=list(block)
        for u,k in zip(J,word,strict=True):arr[int(k)]+=u
        return arr
    assert fill([0]*4,online)==A
    assert len(W)==6 and len(J)<=51 and sorted(J)[-16:]==sorted(B)
    ratios=[]
    for k,(r,e,z,w,v,s) in enumerate(W):
        i,j=divmod(k,2)
        P=[t,Y[i],r]
        mu,required=m.sizes(i,j,t,Y[i])
        assert r==required and mu<A[0]+e
        assert 2*mu-A[-1]>3*(1+q)*A[-1]
        C4=max(fill(P+[e],w))
        C3=max(fill([sum(P)-P[s],P[s],e],v))
        assert C3==z and mu+e>(1+q)*C4 and mu>q*z
        ratios.extend([(mu+e)/C4,(mu+z)/z])
    print('4314 witness length',len(J),'lowest late ratio',float(min(ratios)))
    return min(ratios)

def table():
    raw=(Path(__file__).parent/'mk55a.extract.json.gz').read_bytes()
    assert hashlib.sha256(raw).hexdigest()=='4c0f7d0fe50063c158799e82e5b61f42b0fd7aca9cb9fd2df1c6b8316dd059f8'
    _,T,V=json.loads(gzip.decompress(raw))
    state={'0':([], [0]*4)}
    for n,(p,w,H,S)in sorted(T.items(),key=lambda r:r[1][1]):
        tail,A=state[n]
        assert A==sorted(H)
        for i,u in enumerate(S):
            if u<0:continue
            B=H.copy()
            B[i]+=p
            ent=(sorted(tail+[p],reverse=True)[:16],sorted(B))
            assert state.setdefault(str(u),ent)==ent
    return [(n,state[n][1],sum((sorted(state[n][0][i:i+4])for i in range(0,16,4)),[]))for n in V]

def main():
    test_constants()
    print('rational endpoints checked')
    data=table()
    hist=Counter()
    minval=1
    links=[0]*5
    largest=[0]*5
    for n,A,B in data:
        C=certify(A,B)
        slack=check(A,B,C)
        assert slack>0
        minval=min(minval,F(slack,100000*A[-1]))
        for i,c in enumerate(C[1]):
            links[i]+=len(c)
            largest[i]=max(largest[i],len(c))
        hist[tuple(map(len,C[1]))]+=1
        if n=='4314':
            assert replay(A,B)>F('1.7328407285')
            w,chains=C
            for k in range(5):
                damaged=chains.copy()
                damaged[k]=damaged[k][1:]
                try:check(A,B,(w,damaged))
                except AssertionError:pass
                else:raise AssertionError('missing interval accepted')
    assert len(data)==6912
    print('profiles',len(data),'links',links,'max lengths',largest)
    print('least relative slack',minval,'~',float(minval))
    print('removed first link in each chain, all five rejected')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    main()
