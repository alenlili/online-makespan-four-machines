"""Independent literal enumeration of every edge, without materializing subtrees."""
from hashlib import sha256
from fractions import Fraction as F
from pathlib import Path
from collections import Counter
import sys,gzip,json

def replay(path):
    raw=Path(path).read_bytes();print('digest',sha256(raw).hexdigest(),flush=True)
    price,T,U=json.loads(gzip.decompress(raw))
    front={'0':((),(0,)*4)}
    hits=[];num=4;den=1
    ii=0;counts=Counter()
    def score(n,i,ex,cap,level):
        nonlocal num,den,hits
        counts[level]+=1
        if ex*den<num*cap:num=ex;den=cap;hits=[]
        if ex*den==num*cap:hits.append((n,i,ex,cap))
    def layout(J,w):
        A=[0]*4
        for x,i in zip(J,w,strict=True):
            assert type(x)is int and x>0 and i in '0123'
            A[int(i)]+=x
        return A
    for n,(p,w,H,S)in sorted(T.items(),key=lambda e:len(e[1][1])):
        J,A=front[n];assert tuple(sorted(H))==A and len(S)==4
        assert type(p)is int and p>0 and len(J)<68
        now=J+(p,);cap=max(layout(now,w));ii+=1
        for i,u in enumerate(S):
            B=H.copy();B[i]+=p
            assert type(u)is int and u>=-1
            if u<0:score(n,i,max(B),cap,len(now))
            else:
                val=now,tuple(sorted(B))
                assert front.setdefault(str(u),val)==val
    assert set(T).isdisjoint(U) and set(front)==set(T)|set(U)
    for n,(x,Y,W)in U.items():
        J,A=front[n]
        assert len(J)==68 and len(Y)==3 and len(W)==6
        big=sorted(range(len(J)),key=J.__getitem__,reverse=True)[:3]
        early=['3']*68
        for i,u in enumerate(big):early[u]=str(i)
        bins=layout(J,''.join(early))
        def visit(used,loads,jobs,pack):
            nonlocal ii
            ii+=1
            length=len(used)
            if length==0:p=x
            if length:
                i=min(used[0],2)
                p=Y[i]
            if length>1:
                left=[k for k in range(4)if k!=used[0]]
                j=min(left.index(used[1]),1)
                r,e,z,b,c,s=W[2*i+j]
                p=(r,e,z)[length-2]
            assert type(p)is int and p>0
            P=jobs+(p,)
            if length<3:
                off=pack.copy();off[length]+=p
            elif length==3:
                off=layout(J+P,b+'0123')
            else:
                assert type(s)is int and 0<=s<3
                off=layout(J+P,c+''.join('1'if f==s else '0'for f in range(3))+'23')
            cap=max(off)
            for k in range(4):
                B=loads.copy()
                B[k]+=p
                if k in used or length==4:
                    score((n,used),k,max(B),cap,69+length)
                else:visit(used+(k,),B,P,off)
        visit((),list(A),(),bins)
    print('states',ii,'moves',4*ii,'stops',sum(counts.values()))
    print('depths',dict(sorted(counts.items())))
    print('least',F(num,den),'minimizers',len(hits),hits[:10])
    assert F(num,den)>=F(price)
    return F(num,den)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    replay(sys.argv[1])
