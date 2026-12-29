from rules import *
from pathlib import Path
import shape as cert, json
def arithmetic():
    sols=json.loads((Path(__file__).parent/'docs/shape.json').read_bytes())
    margins=[]
    for support,(key,rows,goal,groups) in zip(sols,cert.systems()):
        assert key[0]=='shape'
        res,_=cert.combine(rows,goal,support)
        margins.append(res)
    assert len(margins)==18 and min(margins)>0
    print('ordinary shape',min(margins[::2]),min(margins[1::2]))
    k=F('.23')
    assert F(5,7)<q and 1<tau<alpha<F('1.01')
    assert F('.9')/alpha-F('.34')>F('1.4')*F('.34')
    assert F('1.33')*4<=R*F('3.13') and F('1.11')<=R*F('.925')
    assert F('.38')<k/(1-2*k) and F('.33')<k/(1-3*k)
    assert 3-3*q<F('1.11')*q and W<F('.33')*q
    assert R*q-(3-q)/3>F('.5')+delta
    assert F('.7')*q>F('.5')+delta
    assert h+F('.7')*q>alpha*(q+delta)
    assert W<min(k*q/(1-2*k),2*k*q) and q-W>2*W
    assert q+delta+h/100<min(alpha*q,h+F('.7')*q)
    assert F('.99')*h+F('.7')*q>q+delta
    assert q+delta-F('.99')*h<F('.7')*q
    assert q-W/100>(q+delta)/alpha
    assert F('.99')*h>F('.31')*(q+delta)
    assert F('.81')*q>F('.8')*q>F('.5')+delta
    assert 1/alpha>F('.99')
    t=F('.23067')
    assert h/alpha>t and q+delta-t<F('2.2')*h
    assert q-W>max(F('.65')*(q+delta),F('1.2')*W)
    assert q+delta<min(F('1.1')*q,F('3.2')*t)
    assert q-W+t-W>F('1.2')*W and W<F('.34')*q
    U=F('.751068');P=F('.565376');V=U-P
    assert (3-h-2*q)/R<U and (R*(h+3*q)-4*q)/(4-R)>P
    assert 2*(q-W)>U and V==F('.185692')
    assert F('.4')*q>U-q+W and F('.26')*q>V and q*R<3
    assert F('.65')>F('1.4')*F('.34') and F('1.46')*F('.38')<1
    assert (4-R)*F('.5')>0 and 3-q*R>0
    Z=F('.06345');C=F('.069')
    assert t>k*(t+3*W)
    assert ((1-q)/alpha+(1-R/4)*(1-1/alpha))*W<Z
    assert t-F('.19')*W>V and W+Z<R*(t-F('.19')*W)
    assert Z<min(F('.28')*t,h*(1+1/tau)/(W+2*q-h)*t)
    assert Z+W*(1-1/alpha**2)<C<F('.33')*t
    assert t-Z>F('.7')*W and t-C>F('2.2')*C
    assert Z<F('.285')*t and alpha-F(68,93)/alpha<F('.285')
    E=F('.004379');low=F('.0405')
    assert (alpha-1/alpha)*W<E
    assert min(t-E,(t+E)/alpha**2-E)-V>low
    assert t/F('3.72')>F('.062')
    assert Z+E-F('.062')<F('.11')*F('.062')
    assert E<F('.11')*low
    assert F('.23')*F('4.33')<1 and 1-q+(1-R/4)*F('.11')<F('.33')
    assert min(1/F('1.01')-F('.33'),1-F('.33')/F('.99'),F(317,417))>F(7,12)
    assert 2*(t-C)+q-W>U
    assert C<2*k*t and Z<F('.34')*t
    assert min(F('.21')*t,t/F('3.72'))-E>F('.044')
    assert min(t-E,(t+E)/alpha**2-E)-F(5,12)*Z>V
    assert t-C+F(7,12)*F('.044')>V
    print('PASS: scalar bounds for the forecast implications')
