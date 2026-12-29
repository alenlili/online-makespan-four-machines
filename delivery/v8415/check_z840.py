"""Exact reduction to a low Z2 opportunity. Prior arithmetic in bridge840.py."""
from zshared840 import *
from bridge840 import root,Ordinary,json,sys,verify,alpha
from zfront840 import details,ZA,Z

def systems():
    m=Ordinary(2,'H','all',False)
    a,b,c,d,Q=m.input
    m.ge(a-F('.215')*(c+Row({7:1})))
    yield 'noM0',m
    for j in (1,2):
        m=Ordinary(j,'H','all',False)
        m.ge(F('.19')*(Row({7:1})+m.input[j])-m.input[0])
        yield 'smallM0/'+str(j),m
    for mode in ('wide','small','fit','final'):
        for j,k in product((1,2),range(3)):
            yield f'{mode}/{j}/{k}',Z(j,k,mode)
    yield 'XA/fit',ZA('fit')
    yield 'XA/full',details(ZA())
    for k in ('wide','small','fit'):
        m=System.__new__(System)
        init(m)
        H,a,g=m.vs('H mU gU')
        w=m.vs('V J S W')
        v=w[0]
        Y=y_terms(m,w,H)
        m.ge(H-v,gamma*v-H,U0*H-g,g-a,F('.01175')*H-g+a,Y[0]-v+g)
        m.ge(dict(wide=g-F('1.11')*a,small=F('.1')*H-a,fit=Y[0]-v+g-F(7,12)*a)[k])
        yield 'single/'+k,m

def scalars():
    t=F('.23067')
    h=q-F('.5');W=h+(11-15*q)/4
    assert t-U0*W>F('.185692')
    assert gamma<alpha and F('.19')*gamma<U0
    assert 1/alpha-U0>F('.75') and F('.2751')>F('.06345')/t
    assert alpha+F('.28')<R*(1-U0)
    assert 1/(alpha*(alpha+F('.28')))>F('.38')
    assert (1-q)+(1-R/4)*r<F('.272')
    assert F('.272')+gamma-1/alpha<F('.29')
    assert F('.29')*F('3.23')<1
    assert 1-F('.272')>F('.7')*gamma
    assert F('.272')*F('3.5')<1
    assert F('.272')<h*(1+q/(q+(11-15*q)/4))/(W+2*q-h)
    assert F('.285')>gamma-F(68,93)/alpha
    assert F('.215')>F('.185')
    assert F('.185')+F('.240')<1
    assert 1+r/2-1/gamma<F('.01175')
    # M is the Y-layer minimum, V the minimum just before Y1.
    assert F('.96')*(F('.29625')-F('.002049'))>F('.282')
    assert 1-U0>F('.75')
    assert 1-F('.3001')>F('.699')
    assert (2+F('.0581')-F('.282'))/R<F('1.026')
    assert F('.699')+2*(1-F('.305'))*F('.282')>F('1.026')
    assert 1/q>1
    print('PASS: Z scalar inequalities')
