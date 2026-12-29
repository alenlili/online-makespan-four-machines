"""Exact scalar margins used in bridge840.md."""
from bridge840 import F,R,q,alpha as A
from highest import plane
from forecast840 import arithmetic
def run():
    arithmetic()
    e=F('.0024');eta=1+e
    t=F('.23067');h=q-F('.5');delta=(11-15*q)/4;W=h+delta
    assert q+delta-F('.96')*h<F('2.23')*h
    assert F('.75')*q>F('.5')+delta
    assert F('.24')*F('1.11')<F('.38')
    assert A+F('.15')<R*F('.76') and 1/A-F('.24')>F('.75')
    assert 1/(A*(A+F('.15')))>F('.38')
    assert F('1.34')*A*F('.38')<1 and F('1.34')*F('.38')<1
    assert F('.06345')*(1+F('2.5'))<t
    assert F('.06345')/t-F('.185')<F('.15')
    assert 4*q>F('3.12')*(9-11*q)
    assert 2*F('1.01')+F('.2')*F('1.01')+F('.01')<F('3.2')
    assert F('.185')*t>F('.0426')
    assert t-F('.069')+F(7,12)*F('.0426')>F('.185692')
    assert F('.75')*t+F(7,12)*F('.185')*t>F('.185692')
    assert F('.004379')<F('.11')*F('.0426')
    assert F('.069')*F('3.32')<t
    assert F(634,417)+1/A-1>F('1.5')
    assert F(317,417)>F('.75') and F(68,93)/A>F('.724')
    assert F('.273')<F('.28') and F('.24')*F('2.72')<F('.75')
    assert F('.002049')/F('.6')<F('.003798')
    assert F('.002049')/F('.1')<F('.021202')
    assert F('.0020484')/(R/2)<e
    for k,E in enumerate([F('.055'),F('.0581')]):
        p=plane(k,2)
        assert p[1]<1+R/2 and (p[3]+2-R/2)*(1-2*k)>0
        assert p[0]+p[1]+p[3]*(1+E)-2*q+(2-R/2)*E<0
    L=F('.29625');U=F('.3001');eps=F('.002049')
    assert 1-q+(1-R/4)*F('.055')-R/2*e>L
    assert 1-q+(1-R/4)*F('.0581')<U
    assert min(F('.75'),F(68,93)/A)>1-L+eps
    assert 1-q+e<L-eps/2
    assert F('.055')-eps/(2-R/2)>F('.053')
    assert 1+F('.053')-U>1-L+eps
    assert F('3.72')*(L-eps)>eta and eta/F('4.17')<L-eps
    assert F('3.2')*U<1
    assert 1-U>F('2.23')*U and eta-(L-eps)<F('2.5')*(L-eps)
    assert F('.28')*eta<L-eps and U<F('.31')
    assert F('.675')*eta<1-U and eta<F('1.1')
    assert eps+(eta-1/eta)*eta<F('.04')*(L-eps)
    assert eta < A and A<F('1.01')
    print('PASS: X, Y and terminal rational comparisons')
if __name__=='__main__':
    if not __debug__:raise RuntimeError()
    run()
