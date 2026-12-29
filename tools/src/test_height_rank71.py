"""Test all six choices with ties, insertion slack, and ordered lengths."""
from fractions import Fraction as F
from itertools import permutations,product,combinations_with_replacement
def run():
    checked=lowered=capped=0
    for v,j,s in combinations_with_replacement(range(3),3):
        for x,y,z in permutations(range(3)):
            u=(v,j,s);i1,i2,i3=u[x],u[y],u[z]
            for heights in product(range(5,10),repeat=3):
                U,W,L=heights
                a,b,top=sorted(heights)
                c=top+1
                previous=sorted([U-i1,W-i2,L-i3])
                L1=min(b,L)
                c1=max(U,W)
                assert L1==a+b-min(U,W)
                assert sorted([U,W,L1])==[a,b,c1]
                allowed=[(0,2,1),(1,2,0),(2,0,1),(2,1,0)]
                assert any([(U,W,L1)[r]for r in order]==[a,b,c1] for order in allowed)
                J=sorted([U-i1,W-i2,L1-i3])
                Y=J[0];Q=Y+J[1]
                assert Y<=previous[0] and Q<=sum(previous[:2])
                assert U+W+L1==a+b+c1 and L1<=b and a+c1<=U+W<=b+c1
                assert 2*Q-Y<=a+b+c1-v-j-s
                assert Y+b-s<=Q<=Y+b-v and Y<=a-v
                assert Q<=a+b-v-j and Y<=b-i3
                checked+=1;lowered+=int(L1<L);capped+=int(c1<c)
    print('height assignments',checked,'third shortened',lowered,'ceiling reduced',capped)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
