"""Independent finite checks of the allowable interval, both boxes, and tie branches."""
from pathlib import Path
from fractions import Fraction as F
from itertools import permutations
from random import Random
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'delivery'))
from farther_boxes import envelope,realize,Window


def direct(d,B):
    q,v,j,s,t,a,c,g,P,x,z,w=d
    low=(a+B+c+t)/(3-q)
    if low>(a+g-t)/(1+q):return False
    # All height data and pair upper bounds in this oracle are integral.
    # With a minimum stop threshold in U, the needed maximum single-job allowance
    # is rational. Collect all breakpoints of the unknown last offset.
    for r,u in ((x,z),(z,x)):
        if low>(a-r)/q:continue
        ch=min((a-r)/q,(a+g-t)/(1+q))-w-u
        for perm in permutations(range(3)):
            lengths=[]
            knots={B,c-a}
            for ix,b in zip(perm,(j,v,s)):
                lengths.append((a-b+(B if ix==1 else 0),int(ix==2)))
            def event(y,h):
                if y[1]!=h[1]:knots.add((h[0]-y[0])/(y[1]-h[1]))
            for m,r0 in lengths:event((m,r0),(ch,0))
            for i in range(3):
                for k in range(i):
                    event((lengths[k][0]+lengths[i][0],lengths[k][1]+lengths[i][1]),(P,0))
            l,b,r0=lengths
            event((l[0]+j,l[1]),(b[0]+(s+v)/2,b[1]))
            event((l[0]+j,l[1]),(r0[0]+(s+v)/2,r0[1]))
            cuts=sorted(x0 for x0 in knots if B<=x0<=c-a)
            for H in cuts+[(a0+b0)/2 for a0,b0 in zip(cuts,cuts[1:])]:
                a1,a2,a3=(d0+d1*H for d0,d1 in lengths)
                p0,p1,_=sorted((a1,a2,a3))
                if p0+p1>P or p0>ch:continue
                h=j+a1
                if abs(v+a2-h)>=abs(s+a2-h) or abs(s+a3-h)>abs(v+a3-h):return True
    return False


def witness_check(d,B):
    q,v,j,s,t,a,c,g,P,x,z,w=d
    l,M,k=realize(d,B)
    first,second,third,last=l
    on_left=abs(v+second-j-first)>=abs(s+second-j-first)
    hs=sorted((j+first,(v if on_left else s)+second,(s if on_left else v)+third))
    assert min(l)>0 and hs[:2]==[a,a+B] and hs[2]<=c
    assert sum(sorted(l[:3])[:2])<=P and last==(1+q)*M-a
    assert a+B+c+t<=(3-q)*M and t+last<=g
    assert last+(z if k else x)<=M and min(l[:3])+w+(x if k else z)<=M
    return k


def run():
    rand=Random(771143)
    tested=empty=tiny=0;roles=[0,0]
    for idx in range(720):
        v,j,s,t=sorted(rand.randint(2,12)for _ in range(4))
        x,z=sorted(rand.randint(1,7)for _ in range(2))
        q=[F(2,3),F(73284071,10**8),F(3,5),F(4,5)][idx%4]
        a=21;c=a+rand.randrange(7)
        g=c+rand.randrange(9)
        w=rand.randrange(5)
        P=2*a-j-s+rand.randint(-1,8)
        d=Window(q,*map(F,(v,j,s,t,a,c,g,P,x,z,w)))
        best=envelope(d)
        probes={F(),F(c-a),F(1,2),F(4,3)}
        if best is not None:
            probes.update([best.offset,best.offset+F(1,10**14),best.offset/2])
        else:empty+=1
        for B in probes:
            got=best is not None and B<=best.offset
            expected=direct(d,B)
            assert got==expected,(d,B,best,expected)
            if got:roles[witness_check(d,B)]+=1
            else:assert realize(d,B) is None
            tiny+=bool(best is not None and B-best.offset==F(1,10**14))
            tested+=1
    print('two-box intervals',tested,'empty windows',empty,'just above',tiny,'reconstructed',roles)
    assert all(roles) and empty>0 and tiny>0
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    run()
