"""Rebuild joint trees from mk55c using exact integer arithmetic."""
from pathlib import Path
import sys, json, gzip
from hashlib import sha256
from fractions import Fraction as F

here=Path(__file__).resolve().parent
base=here.parents[1]/'delivery'
sys.path.insert(0,str(base))
original=F(3519579567575406449,2031106468241763781)
digest='311aa370e62d7bfed954976f6cacbedc571e748f3dd783423da2169a179fea2f'

def source():
    raw=(base/'mk55c.json.gz').read_bytes()
    assert sha256(raw).hexdigest()==digest
    return json.loads(gzip.decompress(raw))

def bins(jobs,word,size):
    a=[0]*size
    for k,g in zip(jobs,word.encode(),strict=True):
        a[g-48]+=k
    return a

def complete(A,J,x,Y,W,R):
    N,D=R.as_integer_ratio()
    Q=N-D
    result=[]
    for o,(_,_,_,b,c,s) in enumerate(W):
        U=list(A)
        h=U.pop(o//2)
        v=U.pop(o%2)
        y=Y[o//2]
        m=min(h+x,v+y)
        r=m-U[0]
        z=[x,y,r]
        B=bins(J,b,4)
        C=bins(J,c,3)
        e0=N*max(p+l for p,l in zip(z,B))//D-m+1
        e1=min((D*m-N*B[3]-1)//Q,(D*m-1)//Q-C[2])
        e=(e0+e1)//2
        u=max(C[0]+sum(z)-z[s],C[1]+z[s],C[2]+e)
        if e1<e0 or Q*u>=D*m:raise ValueError(('packing',o,e1-e0,(D*m-1)//Q-u))
        result.append([r,e,u,b,c,s])
    return result

def rebuild(changes):
    goal,front,tail,early,late=changes
    R=F(goal)
    assert R>original
    _,T,V=source()
    state={'0':((),(0,)*4)}
    assert front.keys()<=T.keys() and tail.keys()<=V.keys()
    for n,w in early.items():T[n][1]=w
    for n,o,b,c,s in late:V[n][2][o][3:]=[b,c,s]
    for n in sorted(T,key=lambda n:len(T[n][1])):
        p,w,H,S=T[n]
        J,A=state.pop(n)
        order=sorted(range(4),key=H.__getitem__)
        newH=[A[order.index(i)] for i in range(4)]
        newp=p+front.get(n,0)
        T[n]=[newp,w,newH,S]
        for i,u in enumerate(S):
            if u<0:continue
            ix=sorted(range(4),key=lambda j:H[j]+p*(j==i))
            v=(J+(newp,),tuple(newH[j]+newp*(j==i) for j in ix))
            assert state.setdefault(str(u),v)==v
    for n,(x,Y,W) in V.items():
        J,A=state[n]
        A=sorted(A)
        if n in tail:
            dx,*dy=tail[n]
            x+=dx
            Y=[y+d for y,d in zip(Y,dy,strict=True)]
        try:V[n]=[x,Y,complete(A,J,x,Y,W,R)]
        except ValueError as e:raise ValueError((n,e.args)) from e
    return [goal,T,V]

