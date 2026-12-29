"""Certificate for the comparison denominator B19, distinct from full OPT."""
from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
import gzip,json

target=F('1.73283883')
digest='64c1c53b5186e31264217c50491e06c9d82c91468c77b3326a1d51ff70aa7e7d'
def load():
    raw=Path(__file__).with_name('subset19.json.gz').read_bytes()
    assert sha256(raw).hexdigest()==digest
    price,N,V=json.loads(gzip.decompress(raw))
    assert F(price)==target
    return N,V

def cap(items,word,k):
    assert len(items)==len(word)
    loads=[0]*4
    J=items[-k:]
    assert sorted(J)==sorted(items)[-k:]
    for t,v in zip(J,word[-k:]):
        assert v in '0123'
        loads[int(v)]+=t
    return max(4*max(loads),sum(items))

def failures(N):
    prev={str(u):(n,j) for n,(_,_,_,S)in N.items()for j,u in enumerate(S)if u>=0}
    for n in ('89819','93024'):
        path=[];key=n
        while key!='0':
            key,i=prev[key];path.append((key,i))
        jobs=[]
        for u,i in reversed(path):
            p,_,H,_=N[u]
            jobs.append(p)
            assert max(H[i]+p,max(H))<target*max(jobs)
        p,w,H,S=N[n];jobs.append(p)
        assert len(jobs)==64 and S[1]==-1
        on=H[1]+p
        assert on==max(on,max(H))
        limit=int(on/target)
        top=sorted(jobs,reverse=True)[:20]
        assert top[-4:]==[137573749941467]*4
        B={(0,0,0,0)}
        for v in top[:16]:
            B={tuple(sorted(r[:i]+(r[i]+v,)+r[i+1:]))
               for r in B for i in range(4) if r[i]+v<=limit}
        assert len(B)==2
        assert max(sum((limit-z)//top[-1]for z in r) for r in B)==3
        assert 4*on>target*cap(jobs,w,19)
        print('B20 obstruction',n,'limit',limit,'top16',sorted(B))

def main():
    N,V=load()
    assert not set(N)&set(V)
    st={'0':((),[0]*4)}
    stops=0;least=F(4);special=0
    for n,(p,w,H,S)in sorted(N.items(),key=lambda pair:len(pair[1][1])):
        J,A=st[n]
        assert type(p)is int and p>0 and len(H)==len(S)==4 and sorted(H)==A
        assert len(J)<68 and all(type(x)is int for x in H+S)
        J=J+(p,)
        if -1 in S:
            den=cap(J,w,19 if len(J)==64 else len(J))
        for i,t in enumerate(S):
            B=H.copy();B[i]+=p
            if t==-1:
                least=min(least,F(4*B[i],den))
                assert 4*B[i]>target*den
                stops+=1;special+=len(J)==64
            else:
                assert t>=0
                nxt=(J,sorted(B))
                assert st.setdefault(str(t),nxt)==nxt
    assert set(st)==set(N)|set(V)
    print('early',len(N),len(V),stops,'64th stops',special,'least',least)
    assert (len(N),len(V),stops)==(2676,1464,6463)
    early=stops
    for n,(x,Y,W) in V.items():
        J,A=st[n]
        assert len(J)==68 and len(Y)==3 and len(W)==6
        assert type(x)is int and x>0
        M=max(J)
        small=sum(J)-sum(sorted(J)[-3:])
        def visit(path,B,P):
            nonlocal least,stops
            t=len(P)
            p=x
            if t:
                i=min(2,path[0]);p=Y[i]
            if t>1:
                j=min(1,[u for u in range(4)if u!=path[0]].index(path[1]))
                r,e,z,b,c,s=W[2*i+j]
                assert s in range(3)
                p=(r,e,z)[t-2]
            assert type(p)is int and p>0
            K=P+(p,)
            if t<3:
                den=4*max(M+max(K),small)
            elif t==3:
                den=cap(J+K,b+'0123',20)
            else:
                word=c+''.join('1'if u==s else '0'for u in range(3))+'23'
                den=cap(J+K,word,21)
            for u in range(4):
                L=B.copy();L[u]+=p
                if u in path or t==4:
                    on=max(L)
                    assert 4*on>target*den,(n,path,u)
                    stops+=1
                    least=min(least,F(4*on,den))
                else:visit(path+(u,),L,K)
        visit((),A,())
    print('late stops',stops-early,'total',stops,'least',least,'threshold',target)
    assert stops==293407 and least>target
    failures(N)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    main()
