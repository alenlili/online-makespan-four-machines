"""Exact additional checks for the quotient. Standard library only."""
from itertools import combinations_with_replacement, permutations
from math import comb
from finite_scale import Game, Realize, graph, solve, safety
from finite_counts import SortedGame, bounds, canonical, order, to_physical, to_labeled, ordered_bound


def counts():
    tested=0
    for k in range(1,7):
        for lo,hi in [(0,0),(0,4),(3,7),(5,9),(8,10)]:
            offsets=tuple(range(1,k+1))
            seen=set()
            records=0
            for x in combinations_with_replacement(range(hi+1),k):
                if not lo<=sum(x)<=hi:continue
                s=tuple(t+r for t,r in zip(x,offsets))
                for p in permutations(s):
                    prefix=[]
                    total=0
                    for a in p:
                        total+=a
                        prefix.append(total)
                    assert 0<prefix[0] and prefix==sorted(set(prefix))
                    assert lo+sum(offsets)<=prefix[-1]<=hi+sum(offsets)
                    assert tuple(prefix) not in seen
                    seen.add(tuple(prefix))
                records+=1
            assert records<=ordered_bound(k,lo,hi)
            assert len(seen)<=comb(hi+sum(offsets),k)-comb(lo-1+sum(offsets),k)
            tested+=len(seen)
    print("permuted tuples",tested)


def precision():
    for k in [*range(2,160),250,500,1000,2000]:
        b=bounds(k)
        N=b.N
        assert ordered_bound(k,0,2*N-1)<1<<(10*k)
        assert ordered_bound(4,N-3,2*N-1)<(2*N)**4
        assert 1<b.moves<Game.standard(k).rounds
        base=1<<((16*k+1).bit_length()-1)
        assert base*N<=b.K+2*N-1<2*base*N
        assert b.exponent==(base.bit_length()-1)*(b.moves-2)
        assert b.height_bits==b.K.bit_length()+b.exponent
    print("precision checks",162)


def compare(k,N,K):
    raw=Game(k,N,K)
    small=SortedGame(k,N,K)
    fine=graph(raw,60000)
    coarse=graph(small,60000)
    assert set(coarse)==set(map(canonical,fine)) and len(coarse)<=small.rounds
    optimum,play,force=solve(coarse)
    assert solve(fine)[0]==optimum
    oracle=to_physical(play)
    safe=set(safety(coarse,optimum)[0])
    for strict in (True,False):
        surviving=safety(coarse,optimum,strict)[0]
        assert {s for s in fine if canonical(s) in surviving}==safety(fine,optimum,strict)[0]
    checked=ties=0
    for v,rows in fine.items():
        u=canonical(v)
        for x,answers in rows.items():
            for r,j in enumerate(order(v)):
                reward,w,b=answers[j]
                assert coarse[u][x][r]==(reward,canonical(w),b)
                if v is None or v.loads.count(v.loads[j])>1:ties+=1
                checked+=1
            if u in safe:
                score,w,_=answers[oracle(v,x)]
                assert score<=optimum and canonical(w) in safe
            if u in force and force[u][1]==x:
                for score,w,_ in answers:
                    assert score>=optimum or force[canonical(w)][0]<force[u][0]
    lifted=to_labeled(force)
    def walk(p):
        a=Realize(raw,optimum,lifted)
        for j in p:
            assert a.job>0 and a.depth<small.rounds
            if a.answer(j):return 1
        return sum(walk(p+(j,)) for j in range(4))
    leaves=walk(())
    print("k,N,K",k,N,K,"states",len(fine),len(coarse),"value",optimum,
          "transitions",checked,"ties",ties,"physical leaves",leaves)


if __name__=="__main__":
    if not __debug__:raise RuntimeError("enable assertions")
    counts()
    precision()
    for params in [(2,4,5),(3,4,4),(2,5,3)]:
        compare(*params)
