"""Self-contained U4 exclusion. Use only after the history hypotheses of U4.md."""
from fractions import Fraction as F

R=F(43321,25000)
BETA=F(724,1000)
LOW=F(67,100)

def exact(x):
    if type(x) not in (F,int):raise TypeError('use integers or fractions')
    return F(x)

def exclude(m,b,g,u1,u3,u4,w1,w4):
    """True excludes this U history. A False result gives no conclusion."""
    m,b,g,u1,u3,u4,w1,w4=map(exact,(m,b,g,u1,u3,u4,w1,w4))
    if not (0<m<=b<=g<=F('1.11')*m and 0<w1<=w4<=u1<=u3<=u4):return False
    if u3>=BETA*m:return False
    v,t=m-u3,g-u4
    if t<v:return True
    if t>F('1.11')*v:return False
    A,D=v-w4,t-w1
    if A<=0 or D>F('1.11')*A or D>F('.33')*v:return False
    return R*min(2*u1,u1+2*w1,u4+w1+LOW*A,u1+w1+2*LOW*A)>=b+u4

def from_prefix(m,b,g,jobs_before_z1):
    """jobs_before_z1 must end before Z1, even when called in Z2."""
    from heapq import nlargest
    items=nlargest(8,map(exact,jobs_before_z1))
    if len(items)!=8:return False
    return exclude(m,b,g,items[3],items[1],items[0],items[7],items[4])

def check():
    if not __debug__:raise RuntimeError('enable assertions')
    assert R==1+F('.73284') and BETA<R-1
    assert BETA<F(68,93)/F('1.0095') and BETA<F(68,93)/F('1.0093714')
    assert R/4*3>1 and 2-R+(1-R/4)*F('.11')<F('.33')
    assert max(F('.33')-1+BETA,F('.11'))<LOW*(1-BETA)
    # Simultaneous outward rounding for the whole rectangle.
    m,b,g=139300,139390,147390
    u1,u3,u4,umax,w1,w4=97630,97730,105610,105740,31900,32430
    v,t=m-u3,g-u4
    A,D=v-w4,t-w1
    assert g<F('1.11')*m and u3<BETA*m and 0<v and t<=F('1.11')*v
    assert A==9140 and D==9880 and D<=F('1.11')*A and D<=F('.33')*v
    lhs=min(2*u1,u1+2*w1,u4+w1+LOW*A,u1+w1+2*LOW*A)
    assert lhs==F('141777.6') and lhs>(b+umax)/R
    print('PASS whole rectangle, margin >=',lhs-(b+umax)/R)
    for Q in (195333,195400):
        m=F(139345);g=F(147337);o=m-F(Q,2)
        tasks=[F(Q,2)]*3+[g-o]+[o-9670]*3+[o-9300]+[F(3000)]*3
        for k in (1,F(1,10**6),F(37,61)):
            assert from_prefix(m*k,m*k,g*k,[v*k for v in tasks])
    assert not from_prefix(139345,139345,147337,[1000]*7)
    assert not exclude(1000,1000,1050,700,724,750,215,215)
    assert not exclude(139345,139345,147337,97660,97660,105652,20000,32430)
    print('PASS both endpoints, scaling and outside-domain fallback')

if __name__=='__main__':check()
