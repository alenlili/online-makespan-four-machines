"""Rational comparisons, strict endpoints, and small exhaustive bin checks."""
from five_projection import *
from itertools import product
from collections import Counter


def constants():
    q=F('.7328');R=1+q
    L=F('3.12');U=F('3.18');d=F('1.01')
    assert 9>11*F('.733')
    assert 4*q/(9-11*q)>L
    assert 2*d*q/(2*q-1)<U
    assert (1+(3*R-4)/(4-R)-1/q)*L>d-R/(4-R)>0
    assert (9-11*q)*U/(4*q)-1<F('.02')
    for m in (L,U):
        e=((3*R-4)*m+R)/(4-R)
        assert e>F('.76')*m and e>F('2.41') and e+1>m
        assert m-d>F('.67')*m and F('1.43')*q>1
        B=((3/q-2)*m-1)/R
        assert B<F('3.27')<2*(m-d)
        assert B-m+d<F('1.10') and (m-q*e)/R<F('.81')
        assert m/q-2*(m-d)<F('.04') and m/q-m+d<F('2.17') and m/q-e<F('1.9')
        assert 2*m-d>F('1.733')*max(3,F('.85')+m-1+F('.02'))
    assert U-1+F('.02')==F('2.2')
    print('constants for all q in [.7328,.733] passed')


def intervals():
    assert union([(1,2),(2,3)])==[(1,2),(2,3)]
    assert intersection([(1,2)],[(2,4)])==[]
    assert intersection([(1,2),(2,4)],[(0,3)])==[(1,2),(2,3)]
    t=Affine(t=F(1))
    y=Affine(y=F(1))
    assert interval(eliminate([t-1,4-t,y-2*t,6-y]))==(1,3)
    assert interval(eliminate([t-3,4-t,y-2*t,6-y])) is None
    assert interval([t-1,4-t,y-2*t,6-y],'y',F(2))==(4,6)
    print('strict endpoints and shared observation passed')


def reference(jobs,caps):
    ans=set()
    for w in product(range(len(caps)),repeat=len(jobs)):
        z=[0]*len(caps)
        for p,i in zip(jobs,w):z[i]+=p
        if all(x<y for x,y in zip(z,caps)):ans.add(tuple(z))
    return ans

def examples():
    jobs=[1]*4+[2]*4+[10]*4
    assert len(list(exact_packs(jobs,F(13))))==3
    for n in (3,4):
        caps=tuple(range(6,6+n))
        for J in ([4,3,1,2,3,4],[5,6,7,1,1],[1,2,3,4,5,6]):
            assert old_packs(J,caps)==reference(J,caps)
    m=Five([13]*4,F('.73284'))
    assert 20*m.q>13 and 10<F('.85')*13 and sum(jobs)-30<=39
    assert m.exact(jobs)==([[],[],[]],[])
    print('labelled bin checks and 12-job exclusion passed')


if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    constants()
    intervals()
    examples()
