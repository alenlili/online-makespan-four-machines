"""Exact upper certificate, and matching adaptive five-job continuation after node 6555."""
from cubic6555 import F,low,high,root,poly,isolate
from collections import Counter
from itertools import product
from fractions import Fraction
from math import ceil
from hashlib import sha256
from pathlib import Path
import gzip,json

A=[469761611717442661,473958239192870197,473958280004894714,474143716136561121]
a,b,c,d=A
T=sum(A)
B0,B1=508761223862600727,504606924517818930
PSTAR=1728568331548460
USTAR=3587868
SSTAR=1012216467587237328
ESTAR=879605379460943497
CWORDS=['11221122112211111222001200110222111111120002000002221111112211121122',
        '11111111111100221122222211221111112211221112222211111222112211121221']

def source():
    raw=Path(__file__).with_name('mk55b.extract.json.gz').read_bytes()
    assert sha256(raw).hexdigest()=='e6f1eec2dd29443e16c3aca5a843664737a924e1294d1e45fe030777d8d2f669'
    _,nodes,tails=json.loads(gzip.decompress(raw))
    prev={str(u):(n,j) for n,(_,_,_,S)in nodes.items()for j,u in enumerate(S)if u>=0}
    n='6555'
    rev=[]
    while n!='0':
        n,j=prev[n]
        rev.append((n,j))
    J=[]
    V=[0]*4
    for n,j in reversed(rev):
        p,_,H,S=nodes[n]
        assert sorted(H)==V
        J.append(p)
        V=sorted(v+(i==j)*p for i,v in enumerate(H))
        assert max(V)<(1+low)*max(J)
    assert len(J)==68 and A==V and T==sum(J)
    assert sorted(J)[:16]==J[:16] and min(J[16:])==4435067311
    assert 2*low*sorted(J)[-4]>d and max(J)<d
    return J,tails['6555']

def triangle():
    q=low
    p=(9-7*q)/(4*q)
    s=1/p
    l=1/q-1
    D=c-a
    left=(d*(1+s)+D)/(p-s)
    mid=(a+b+d+D)/(p-l)
    right=(a+b-s*d)/(s-l)
    assert 0<l<s<1<p and left<mid<right
    V=[(left,s*(left+d)),(mid,l*mid+a+b),(right,l*right+a+b)]
    for H,J in V:
        assert 0<J<H<J+D
        assert s*(H+d)<=J<=min(p*H-d-D,l*H+a+b)
    return V

def capacities(j,H,J):
    q=low;R=1+q
    m=[J,H][j]
    P=[H-b,J-a,m-[c,a][j]]
    S=T+sum(P)
    assert S==H+J+m+d+j*(c-a)
    lo=(R*S-4*m)/(4-R)
    hi=3*m/q-S
    assert 0<lo<=hi
    B=[(m+hi)/R-v for v in P]+[(m-q*lo)/R]
    return B,[m/q-sum(P)+v for v in P]

def tuples(n,k):
    if k==1:
        yield (n,)
        return
    for i in range(n+1):
        for t in tuples(n-i,k-1):yield (i,)+t

def boxes(items,caps):
    seen={(0,0,0,0)}
    room=sum(caps)
    need=sum(items)
    assert room>=need
    for p,r in sorted(Counter(items).items(),reverse=True):
        counts=list(tuples(r,4))
        after=set()
        for a in seen:
            for z in counts:
                t=tuple(v+p*k for v,k in zip(a,z))
                if all(v<=w for v,w in zip(t,caps)):after.add(t)
        seen=after
    return sorted(seen)

def affine(j,B):
    # All rows are A H + B J + C > 0. H=b+t, J=a+y.
    q=low
    R=1+q
    D=c-a
    p=(9-7*q)/(4*q)
    l=1/q-1
    rows=[(-1,p,-d),(p,-1,-d-D),(l,-1,a+b)]
    M,N=j,1-j
    k=[c,a][j]
    # S=(1+M)H+(1+N)J+d+jD
    w=d+j*D
    rows.append((3*M-q*(1+M),3*N-q*(1+N),-q*w-(3-q)*B[3]))
    for h,v,f,z in [(1,0,b,B[0]),(0,1,a,B[1]),(M,N,k,B[2])]:
        rows.append((M-q*h,N-q*v,q*(f-z)-B[3]))
        rows.append((3*M-q-q*R*h,3*N-q-q*R*v,q*(R*(f-z)-w)))
    return rows

def possible(rows):
    flat=[(x,z) for x,y,z in rows if not y]
    lower=[(-x/y,-z/y) for x,y,z in rows if y>0]
    upper=[(-x/y,-z/y) for x,y,z in rows if y<0]
    flat.extend((a-c,b-d)for a,b in upper for c,d in lower)
    if any(x==0 and z<=0 for x,z in flat):return False
    return max(-z/x for x,z in flat if x>0)<min(-z/x for x,z in flat if x<0)

def four_machine(J):
    options=[]
    for j in (0,1):
        raw=[capacities(j,H,Y)for H,Y in triangle()]
        caps=[ceil(max(v))-1 for v in zip(*(r[0]for r in raw))]
        solo=[i for i,c in enumerate(zip(*(r[1]for r in raw)))if max(c)>0]
        assert solo==[j+1]
        packs=boxes(J[24:],caps)
        print('second',j,'only solo',solo[0],'four bounds',caps,'vectors',len(packs))
        options.append([(B,affine(j,B))for B in packs])
    joint=[(u,v)for (u,r),(v,s)in product(*options)if possible(r+s)]
    assert joint and {(u[2],v[2])for u,v in joint}=={(B0,B1)}
    print('joint pairs',len(joint),'old loads at r at least',B0,B1)

def sums(J,lo,hi):
    """All subset sums in a closed rational or integer interval."""
    groups=sorted(Counter(J).items(),reverse=True)
    result=set()
    def visit(i,x,total):
        if x>hi or x+total<lo:return
        if i==len(groups):
            result.add(x)
            return
        p,m=groups[i]
        for k in range(m+1):visit(i+1,x+k*p,total-p*m)
    visit(0,0,sum(J))
    return result

def heights(q,P,U):
    l=1/q-1
    H=(b+c-P+l*(a+b-U))/(1-l*l)
    Y=l*H+a+b-U
    assert H==l*Y+b+c-P
    return H,Y

def three_machine(J):
    q=low;R=1+q;l=1/q-1
    H,Y=heights(q,0,0)
    K=1-(1+R)*l*l/(1-l*l)
    M=(1+R)*l/(1-l*l)
    V=l*Y+a+R*(l*Y+c-B0)-T
    W=l*H+a+R*(l*H+a-B1)-T
    assert M>K>0
    Plo=-V/K
    Phi=(K*V+M*W)/(M*M-K*K)
    small=sum(J[:16])
    assert small==7205216
    assert sums(J[16:],Plo-small,Phi)=={PSTAR}
    Uhi=(K*(PSTAR+small)+V)/M
    assert Uhi<min(J[16:])
    print('P range',int(Plo),ceil(Phi),'large part',PSTAR,'U below',ceil(Uhi))
    # Giving P its smallest value only enlarges the feasible interval.
    H,_=heights(q,PSTAR,0)
    ks=l*H+a
    ke=R*(ks-B1)
    big=sums(J[16:],T-small-ke,ks)
    assert len(big)==2
    # Split the first sixteen jobs into the pair, the single and the e bin.
    splits={(0,0)}
    for p in J[:16]:
        splits=splits|{(x+p,y) for x,y in splits}|{(x,y+p) for x,y in splits}
    winners=set()
    ss=l*l/(1-l*l)
    for u,k in splits:
        for v in big:
            s=v+k
            if s<ks-ss*u and T-s-u<ke-R*ss*u:winners.add((u,s,T-u-s))
    assert winners=={(USTAR,SSTAR,ESTAR)}
    print('large single sums',sorted(big),'small splits',len(splits),'sole survivor',sorted(winners))
    f=a-(b+c-PSTAR)+b-USTAR
    g=b+c-PSTAR-2*(b-USTAR)-2*B1
    h=b-USTAR+B1
    assert poly==(h+ESTAR,g+h-2*ESTAR,f+g,f)
    H,_=heights(root,PSTAR,USTAR)
    assert (1+root)*((1/root-1)*H+a-B1)==ESTAR

def layout(J,word,n):
    assert len(word)==len(J) and all(ch in '0123'[:n]for ch in word)
    V=[0]*n
    for p,g in zip(J,word):V[int(g)]+=p
    return V

def witness(J,old):
    q=root;R=1+q
    H,Y=heights(q,PSTAR,USTAR)
    assert Y<H<Y+c-a
    t=H-b
    yy=[old[1][0],Y-a,old[1][2]-5000000000]
    assert R*3*d<2*F('3.12')*d-d
    hits=[]
    for i,j in product(range(3),range(2)):
        y=yy[i]
        M=A.copy()
        u=M.pop(i);v=M.pop(j);k=M[0]
        m=min(t+u,y+v)
        P=[t,y,m-k]
        assert m>F('3.12')*d and min(P)>0
        _,_,_,w,z,s=old[2][2*i+j]
        if i==1:z=CWORDS[j]
        B=layout(J,w,4)
        C=layout(J,z,3)
        if i==1:
            assert C[0]==[PSTAR,USTAR][j]
            assert B[2]==[B0,B1][j] and s==j+1
        cap=max(p+v for p,v in zip(P,B[:3]))
        e=R*cap-m
        assert e>0 and a+e>m
        assert B[3]+e<=cap
        assert max(sum(P)-P[s]+C[0],P[s]+C[1],e+C[2])<=m/q
        assert max(P)+max(J)<3*d and sum(J)-sum(sorted(J)[-3:])<3*d
        if max(sum(P)-P[s]+C[0],P[s]+C[1],e+C[2])==m/q:hits.append((i,j))
    print('exact witnesses',6,'tight three-machine bounds',hits)

def main():
    isolate()
    J,tail=source()
    four_machine(J)
    three_machine(J)
    witness(J,tail)
    print('PASS 6555 cubic between',low,high)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    main()
