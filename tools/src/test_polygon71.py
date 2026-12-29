"""Compare clipping to exact pair elimination in small dimension and to all vertices."""
from itertools import combinations
from random import Random
from interval71 import interval,cut,Empty
from polygon71 import *


def run():
    rnd=Random(155731)
    num=empty=vertices=0
    for k in range(502):
        rows=[(rnd.randint(-7,7),rnd.randint(-4,4),rnd.randint(-4,4))for _ in range(k%10)]
        if k==500:rows=[(0,1,-1),(0,-1,1)]
        if k==501:rows=[(-5,2,0),(5,-2,0),(-5,0,2),(5,0,-2)]
        p=polygon(rows)
        try:
            lo,hi=interval(cut(rows,2))
        except Empty:
            assert p is None
            empty+=1
            continue
        assert p and p[1]==(lo,hi)
        raw=rows+[(-2,1,0),(3,-1,0),(-2,0,1),(3,0,-1)]
        after=p[0]
        def contained(U,V):
            n=0
            for x,y in combinations(U,2):
                point=det(x,y)
                if not point[0]:continue
                if point[0]<0:point=tuple(-k for k in point)
                if min(apply(q,point) for q in U)<0:continue
                assert all(apply(q,point)>=0 for q in V)
                n+=1
            assert n
            return n
        vertices+=contained(raw,after)+contained(after,raw)
        num+=1
    print('clipped polygons',num,'empty',empty,'two-way vertex checks',vertices)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
