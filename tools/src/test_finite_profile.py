"""Independent checks of the compressed scheduling game and the two error estimates."""
from finite_profile import *
from finite_scale import graph,solve,Realize,safety
from finite_counts import to_physical,to_labeled
from test_finite_scale import off
from random import Random
from itertools import product
from math import isqrt

def regime():
    samples=sorted({*range(2,1500),*(2**j+v for j in range(2,42)for v in (-1,0,1)),
                    *(j**3+v for j in range(2,90)for v in (-1,0,1))})
    for k in samples:
        m,D,W=settings(k)
        assert (m-1)**3<k<=m**3 and W<=k<2*W
        g=Game.standard(k)
        assert 2*g.N/W+m<=266*k and 2*g.N/(m*W)+1<=261*m*m
        assert (2*g.N+3)*7*k<=g.K
        assert (F(1,7*k)+4*(1+F(1,k)))*10*k*k<g.N-3
        assert F(8,7)+F(1,10)*(F(3,4)+F(3,2)+1+F(1,k))<F(8,5)
        assert 4*F(3*k,2)<=F(3,32*k)*(g.N-3)
        assert F(7,4)*(F(3,32)+F(8,5))<3
        assert 4*4*16*266*2<379**2
    print('integer regimes',len(samples))


def class_lists(seq,profile,k):
    m,D,W=settings(k)
    raw=defaultdict(list)
    target=defaultdict(list)
    exact=[]
    def key(u,x):return (u,x//W if x<m*W else -x)
    for u,x in seq:
        if x>=W<<u:raw[key(u,x)].append(F(x,1<<u))
    assert tuple(sorted(profile))==profile
    assert len(profile)==len(set(t[:3]for t in profile))
    for u,d,l,n,t in profile:
        a=balanced(n,t)
        if d<0:assert (l,)*n==a and l>=m*W
        else:
            assert 0<=d<=D and W<=l<m*W
            assert l%(W>>d)==0 and min(a)>=l and max(a)<l+(W>>d)
            if d!=D:assert n<=(1<<d)//(2*m*D)
        assert l>=W<<u
        target[key(u,l)].extend(F(x,1<<u)for x in a)
    assert raw.keys()==target.keys()
    E=0;changed=0
    for label in raw:
        A=sorted(raw[label]);B=sorted(target[label])
        assert len(A)==len(B) and sum(A)==sum(B)
        assert max(A+B)-min(A+B)<W
        diff=0;hi=0
        for a,b in zip(A,B):
            diff+=b-a
            assert diff>=0
            hi=max(hi,diff)
        if hi:
            changed+=1
            assert label[1]>0
        E+=hi
        exact.append((A,B))
    assert E<=W
    return exact,E,changed


def snapshots():
    rng=Random(11903)
    count=0;checks=0;swaps=0;actual=0;levels=set()
    for k in (4096,8193,65536,1048576):
        m,D,W=settings(k)
        for iteration in range(5):
            seq=[];table=()
            for u in (2,1,0):
                if u!=2:
                    table=older(table,2,k)
                    seq=[(j+1,x)for j,x in seq]
                for i in (1,2,4,5,6,m):
                    width=max(4,W//(8*m*D))
                    mid=i*W
                    for j in range(14):
                        x=mid+(rng.randrange(width)if j<12 else rng.randrange(W))
                        table=insert(table,x,k)
                        seq.append((0,x))
                        count+=1
                groups,E,n=class_lists(seq,table,k)
                actual+=n
                levels.update(d for _,d,l,n,t in table if d>=0)
                for way in (0,1):
                    for _ in range(4):
                        test=[]
                        for A,B in groups:
                            old,new=(A,B)if not way else (B,A)
                            labels=[rng.randrange(4)for _ in old]
                            test.append((old,labels,new[::-1]))
                        # All three ages have denominators dividing four.
                        ticks=[([int(x*4) for x in A],lab,[int(x*4) for x in B])for A,lab,B in test]
                        dif,got,it=relocate(ticks)
                        dif=tuple(F(x,4)for x in dif)
                        assert max(dif)<=F(3*W,2) and sum(dif)==0
                        tot=[0]*4
                        for (A,labels,B),ans in zip(test,got,strict=True):
                            assert sorted(ans)==sorted(labels)
                            for i,a,j,b in zip(labels,A,ans,B,strict=True):tot[j]+=b;tot[i]-=a
                        assert tuple(tot)==dif
                        swaps+=it
                        checks+=1
    assert swaps and actual and len(levels)>3
    print('updates',count,'nontrivial class prefixes',actual,'depths',sorted(levels))
    print('assignment transfers',checks,'strict swaps',swaps)


def transfers():
    total=0;minimum=0
    for groups in [([2,2,5,5],[3,3,4,4]),([5,6,8],[6,6,7]),([1,4,4],[3,3,3])]:
        A,B=groups
        for old,new in [(A,B),(B,A)]:
            for labels in product(range(4),repeat=len(A)):
                d,who,it=relocate([(old,labels,new[::-1])])
                assert max(d)<=F(9,2)
                total+=1
    # Consecutive groups with disjoint values, at most W within each.
    groups=[([i,i+4],[0,3],[i+4,i])for i in range(3,120,7)]
    d,_,n=relocate(groups)
    assert n==len(groups) and not any(d)
    print('exhaustive small assignments',total,'disjoint groups',len(groups))


def graphs():
    for game in (SortedProfile(2,2,3),SortedProfile(3,3,4),SortedProfile(4,4,5)):
        edges=graph(game,24000)
        val,play,fo=solve(edges)
        class Labeled(ProfileGame):
            @property
            def rounds(self):return len(edges)
        physical=Labeled(game.k,game.N,game.K)
        p=to_physical(play)
        forced=to_labeled(fo)
        assert None not in safety(edges,val,True)[0]
        n=0;leaves=0
        for node,sets in edges.items():
            for x,choices in sets.items():
                a,h=node if node else ((0,0,0,0),())
                t=insert(h,x,game.k)
                alt=exact_jobs(t)
                price=max(F(sum(a)+x,4),off(alt)if alt else 0)
                for i,(v,new,B) in enumerate(choices):
                    raw=list(a);raw[i]+=x
                    assert F(max(raw),price)==v
                    assert tuple(sorted(b//B for b in raw))==new.loads
                    n+=1
                if (node,x)in play:
                    assert physical.step(node,x,p(node,x))[0]<=val
        def tree(path):
            nonlocal leaves
            run=Realize(physical,val,forced)
            for j in path:
                if run.answer(j):leaves+=1;return
            for j in range(4):tree(path+(j,))
        tree(())
        print('auxiliary k,N,K,states,edges,value,stops',game.k,game.N,game.K,len(edges),n,val,leaves)


def tests():
    rng=Random(220303)
    lower=upper=0
    for k in (2,3,8,11,4096):
        game=ProfileGame.standard(k)
        for run in range(4):
            st=None
            d=1;loads=[0]*4;seq=[]
            for i in range(8):
                x=[game.N,1,k,game.N//2,game.N//2+3,2*game.N,game.K,game.K//3][i]
                j=rng.randrange(4)
                seq.append(x*d);loads[j]+=x*d
                v,st,B=game.step(st,x,j)
                assert F(max(loads),off(seq))>=v/(1+F(3,32*k))
                d*=B
                assert st.loads==tuple(q//d for q in loads)
                lower+=1
            def play(state,x):return (run+x)%4
            a=ProfileLift(k,play)
            real=[];ratio=1;resets=0
            for i,item in enumerate((1,F(k,2),k-1,game.N+4,k+3,game.K+1,k-1,k-1,game.K+2)):
                x=(a.unit or 1)*item
                old=a.unit
                real.append(x)
                a.push(x)
                if old and x>old*game.K:resets+=1
                ratio=max(ratio,a.last[0])
                opt=off(real)
                assert max(a.actual)<=ratio*opt*(1+F(8,5*k))
                assert a.unit*10*k*k<opt
                assert 0<=sum(a.debt)<k*a.unit and max(a.debt)<=k*a.unit
                upper+=1
            assert resets==2
    print('physical integer prefixes',lower,'real lift prefixes',upper)


if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable asserts')
    regime()
    transfers()
    snapshots()
    graphs()
    tests()
