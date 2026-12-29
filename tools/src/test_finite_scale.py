"""Exact checks of both directions. No enumeration of a standard-sized graph."""
from fractions import Fraction as F
from itertools import product
from random import Random
from finite_scale import Game, Lift, Realize, constants, graph, makespan, safety, solve

def off(seq):
    """Independent labeled-machine capacity search for short integer/rational paths."""
    seq=sorted(seq,reverse=True)
    lo=max(seq[0],F(sum(seq),4))
    best=sum(seq)
    used=[0]*4
    def visit(i):
        nonlocal best
        if i==len(seq):
            best=min(best,max(used))
            return
        seen=set()
        for j,y in enumerate(used):
            if best==lo:return
            if y in seen or y+seq[i]>=best:continue
            seen.add(y)
            used[j]+=seq[i]
            visit(i+1)
            used[j]=y
    visit(0)
    return best

def small_graph():
    for game in (Game(2,2,4),Game(3,3,5),Game(4,4,4)):
        edges=graph(game,20000)
        value,play,force=solve(edges)
        assert value>=1 and None not in safety(edges,value,True)[0]
        assert len(edges)<=game.rounds
        nodes=0
        def try_all(path):
            nonlocal nodes
            a=Realize(game,value,force)
            for j in path:
                assert a.job>0
                if a.answer(j):
                    nodes+=1
                    return
            for j in range(4):try_all(path+(j,))
        try_all(())
        assert nodes>=4
        print('auxiliary game N,K,k,states,value,leaves',game.N,game.K,game.k,len(edges),value,nodes)
    try:graph(Game.standard(2),5)
    except OverflowError:pass
    else:raise AssertionError()

def normalized(k,seq):
    g=Game.standard(k)
    d=1;state=None;loads=[0]*4;jobs=[]
    for i,(x,j) in enumerate(seq):
        old=d;loads[j]+=x*d;jobs.append(x*d)
        assert jobs[-1]<=g.K*(16*k+2)**i
        raw=[t//d for t in loads]
        h=tuple(sorted((p//d for p in jobs),reverse=True)[:k])
        P=max(F(sum(raw),4),makespan(h))
        val,state,b=g.step(state,x,j)
        assert val==F(max(raw),P) and 1<=b<=16*k+2
        if i<12:
            optimum=off(jobs)
            assert optimum<=old*P*(1+F(3,k))
            assert max(loads)/F(optimum)>=val/(1+F(3,k))
        d*=b
        assert state.loads==tuple(t//d for t in loads)
        assert state.top==tuple(sorted((p//d for p in jobs if p>=d),reverse=True)[:k])

def lifted(k,policy,recipe):
    g=Game.standard(k)
    def play(state,x):
        if state is None:return 0
        if policy==0:return min(range(4),key=state.loads.__getitem__)
        if policy==1:return 3
        return (sum(state.loads)+x)%4
    a=Lift(k,play);z=Lift(k,play)
    history=[]
    factor=F(12345678910111213,987654323)
    score=1;last_b=None;count=[0]*5
    for item in recipe:
        e=a.unit or F(1)
        w=F(item)*e
        last=a.last;old=a.state
        tmp=list(a.actual)
        j=a.push(w)
        tmp[j]+=w
        assert a.actual==tmp
        assert z.push(w*factor)==j and z.unit==a.unit*factor and z.state==a.state
        assert z.actual==[t*factor for t in a.actual] and z.debt==[t*factor for t in a.debt]
        history.append(w)
        d=a.unit
        if old:
            assert d>=e
            if w>g.K*e:count[0]+=1
            if w<k*e:count[1+int(last is not a.last)]+=1
        assert 0<=sum(a.debt)<k*d and max(a.debt)<=k*d
        assert all(x<=y+u and y<(h+1)*d for x,y,u,h in zip(a.actual,a.virtual,a.debt,a.state.loads))
        if last is not a.last:
            val,x,m,r,b=a.last
            if b>1:count[3]+=1
            if min(a.debt)<0:count[4]+=1
            score=max(score,val)
            raw=list(old.loads if old else (0,)*4)
            raw[m]+=x
            last_b=(raw,r,r*max(raw)/val)
        raw,r,P=last_b
        assert max(a.actual)<=r*max(raw)+(k+1)*d
        assert sum(a.virtual)<=(1+F(1,k))*sum(history)
        low=max(F(sum(history),4),max(history))
        assert d*10*k*k<low
        if len(history)<=12:
            opt=off(history)
            assert P<=(1+F(9,8*k))*opt+3*k*d/4
            assert max(a.actual)<=(1+F(27,20*k))*score*opt
    return count

def run():
    for k in (*range(2,2049),10**10,10**40):constants(k)
    for a in product(range(1,4),repeat=6):
        assert makespan(a)==off(a)
    small_graph()
    rng=Random(8407287)
    cnt=[0]*5
    n=0
    for k in (2,3,4,5,6,8):
        g=Game.standard(k)
        for rep in range(15):
            letters=(1,k-1,k,k+1,g.N-1,g.N,g.N+1,2*g.N-1,g.K-1,g.K)
            seq=[(g.N,rep%4)]+[(rng.choice(letters),rng.randrange(4)) for _ in range(46)]
            normalized(k,seq)
            choices=(F(k,100),F(k,3),F(2*k,3),k-F(1,11),k,k+F(1,97),g.N-1,g.K,g.K+1,g.K*100+F(1,7))
            recipe=[g.N,F(k,3),F(k,3),F(k,3),k-F(1,17),g.K+1,g.K,k+F(1,2),2*g.N-1]+[rng.choice(choices) for _ in range(50)]
            got=lifted(k,rep%3,recipe)
            cnt=[x+y for x,y in zip(cnt,got)]
            n+=len(seq)+len(recipe)
    assert all(cnt)
    print('standard transitions and physical inputs',n)
    print('giant, tiny deferred, tiny issued, division, negative debt events',*cnt)
    print('exact checks passed')

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
