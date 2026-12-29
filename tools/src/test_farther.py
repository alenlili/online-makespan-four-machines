"""Compare the local formula with a direct rank-and-height enumeration."""
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'delivery'))
from farther import jobs,witness

def play(v,j,s,seq):
    x,y,z=seq
    assert min(seq)>0
    k=int(s>v and v+s+2*y>2*(x+j))
    q,r=(s,v)if k else (v,s)
    return k,sorted((x+j,y+q,z+r)),sum(sorted(seq)[:2]),min(seq)

def exhaust():
    seen=[0,0];total=0;absent=0
    # All budgets and f,j,B,C are integers. The only movable height has break
    # points at multiples of 1/2. Quarter steps also represent every open side.
    for f in range(7):
        for j in range(f+1):
            for B in range(6):
                for C in range(B,7):
                    pairs=set()
                    for top in range(4*B,4*C+1):
                        for h1,h2,h3 in set(permutations((0,4*B,top))):
                            for k in (0,1):
                                t,r=(4*f,0) if k else (0,4*f)
                                p=(h1-4*j,h2-t,h3-r)
                                actual=int(f>0 and 4*f+2*p[1]>2*h1)
                                if actual==k:pairs.add((sum(sorted(p)[:2])+4*(j+f),min(p)+4*f))
                    for D in range(10):
                        for U in range(8):
                            total+=1
                            expected=any(d<=4*D and u<=4*U for d,u in pairs)
                            ans=witness(f,j,B,C,D,U)
                            assert (ans is not None)==expected,(f,j,B,C,D,U,ans,pairs)
                            if not expected:absent+=1;continue
                            x,y,z,k=ans
                            heights=sorted([x,y,z])
                            assert heights[:2]==[0,B] and heights[2]<=C
                            lengths=(x-j,z-f,y)if k else (x-j,y,z-f)
                            assert k==int(f>0 and f+2*lengths[1]>2*x)
                            assert sum(sorted(lengths)[:2])+j+f<=D and min(lengths)+f<=U
                            seen[k]+=1
    print('comparisons',total,'absent',absent,'attained',seen)
    assert all(seen)

def boundary():
    # f=6, J=S and B=1. On the heavy answer, D,C must exceed 3.
    checks=0
    for scale in (F(1),F(7,19),F(10000001)):
        v,j,s,a,b=[scale*k for k in (4,10,10,25,26)]
        for d in (F(-1,10**9),F(0),F(1,10**9),F(1,3)):
            cap=(3+d)*scale
            c=a+cap
            pair=2*a-j-s+cap
            single=a-s
            seq=jobs(v,j,s,a,b,c,pair,single)
            assert (seq is not None)==(d>0)
            if seq:
                k,h,p,u=play(v,j,s,seq)
                assert k==1 and h[:2]==[a,b] and h[2]<=c and p<=pair and u<=single
            checks+=1
    # The first necessary inequalities alone permit this infeasible point.
    assert 2*3>=6 and 2*3>=6 and 3>=min(3,1+6)
    assert witness(6,6,1,3,3,0) is None
    assert witness(6,3,1,3,3,0) is None
    assert witness(6,3,1,4,4,0) is not None
    print('strict boundary and scaling',checks)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    boundary()
    exhaust()
