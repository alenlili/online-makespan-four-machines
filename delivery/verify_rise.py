"Exact six-reply checker. Supply the tree, target fraction and expected counts."
from fractions import Fraction
from itertools import product

def solve(data,target,counts):
    advertised,nodes,tail=data
    assert Fraction(advertised)<=target
    N,D=target.numerator,target.denominator
    q=N-D
    state={'0':((),(0,)*4)}
    stops=0
    assert not set(nodes)&set(tail)
    for n in sorted(nodes,key=lambda x:len(nodes[x][1])):
        t,o,H,S=nodes[n]
        J,A=state[n]
        assert len(J)<68 and type(t)is int and t>0
        assert len(o)==len(J)+1 and set(o)<=set('0123')
        assert tuple(sorted(H))==A and all(type(v)is int for v in H)
        assert len(S)==4 and all(type(v)is int and v>=-1 for v in S)
        J=J+(t,)
        cap=max(sum(p for p,g in zip(J,o,strict=True)if g==s) for s in '0123')
        for j,u in enumerate(S):
            B=list(H)
            B[j]+=t
            if u<0:
                assert D*B[j]>N*cap
                stops+=1
            else:
                value=(J,tuple(sorted(B)))
                assert state.setdefault(str(u),value)==value
    assert set(state)==set(nodes)|set(tail)
    assert stops==counts[2]
    sharp=[];cases=0
    for n,(x,ys,V) in tail.items():
        J,A=state[n]
        assert len(J)==68 and len(ys)==3 and len(V)==6
        assert A[0]>0 and 100*A[-1]<=101*A[0]
        a=sorted(J,reverse=True)
        rest=sum(a[3:])
        assert type(x)is int and x>0
        for i,j in product(range(3),range(2)):
            H=list(A)
            h=H.pop(i)
            b=H.pop(j)
            k=H[0]
            y=ys[i]
            r,e,z,w,v,s=V[2*i+j]
            assert type(s)is int and s in range(3)
            assert all(type(u)is int and u>0 for u in (y,r,e,z))
            m=min(h+x,b+y)
            assert k+r==m and A[0]+e>m
            # Each repeat before job four exceeds the ratio already.
            assert D*(h+x+y)>N*max(rest,a[0]+max(x,y))
            assert D*(m+r)>N*max(rest,a[0]+max(x,y,r))
            assert len(w)==68 and len(v)==68 and set(w)<=set('0123') and set(v)<=set('012')
            loads=[x,y,r,e]
            for a1,u in zip(J,w,strict=True):loads[int(u)]+=a1
            assert D*(m+e)>=N*max(loads)
            P=[x,y,r]
            lone=P.pop(s)
            loads3=[sum(P),lone,e]
            for a1,u in zip(J,v,strict=True):loads3[int(u)]+=a1
            assert max(loads3)<=z and D*m>=q*z
            if D*(m+e)==N*max(loads):sharp.append((n,i,j,4))
            if D*m==q*z:sharp.append((n,i,j,5))
            cases+=1
    print('front',len(nodes),'terminals',len(tail),'early stops',stops,'cases',cases)
    print('bound',target,'sharp representatives',sharp)
    assert (len(nodes),len(tail))==counts[:2] and cases==6*counts[1]
    return sharp
