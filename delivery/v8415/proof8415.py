"""Unbounded histories. X and Y support shifts and the last Z3 decision."""
from bridge840 import F,alpha,root,Row,product,sys,json,verify
from highest import Fork,assignment,add_lower,SUBTREES,plane
from ybridge840 import YProject,W
from zshared840 import ZJoint

target=F('.7328415')
shift=[tuple(map(F,k)) for k in [
    ('.00007296','.00003196','.00019268'),
    ('.00050585','.00019155','.0006999')]]
r=F('.006291')
gamma=1+r
p0=W[1]
curves=((1+r/p0-1/gamma,p0/gamma-1+1/p0),
        (r*(1/p0+1/(p0-1)),p0/(p0-1)-1+1/p0))
def spread():
    return max((A+B+abs(D-C-A)*r)/(1+max(A+C,D))
               for A,C in curves for B,D in curves)

class TerminalFork(Fork):
    def add_terminal(self,*args,**kwargs):
        original=self.q
        self.q=target
        try:return super().add_terminal(*args,**kwargs)
        finally:self.q=original

def at(m,key):
    return Row({m.names.index(key):1})

def xmodel(k,j,sel):
    m=TerminalFork(paths=SUBTREES[j],insert=assignment(sel),gate=False)
    a,b,c,g,Q=m.input
    m.ge(g-F('1.055')*a,F('1.0581')*a-g,plane(0,2),plane(1,2))
    H=c+at(m,'x')
    y=at(m,'x2')
    m.ge(a-F('.19')*H,F('.24')*H-g,alpha*(a+y)-H,alpha*H-y-g,H-F('4.17')*c)
    if j==2:m.ge(*(plane(k,i)-shift[k][i]*a for i in [0,1]))
    m.ge(shift[k][j]*a-plane(k,j))
    return add_lower(m,SUBTREES[j])

def apply_cut(m,tag,end):
    a,b,d,Q=[at(m,tag+k) for k in ('a','b',end,'Q')]
    for k,h in enumerate(shift):
        u=plane(k,2)
        m.ge((u[0]-h[2])*a+u[1]*b+u[3]*d-Q)

def ymodel():
    m=YProject(W,limit=r)
    for i in ('10','12','20','21'):apply_cut(m,i+'/','d')
    return m

def zmodel():
    m=ZJoint((1,),strict=1,maxgap=spread())
    H,a,b,c,g,U,y=[at(m,k) for k in m.names[:7]]
    for j in range(3):
        vals=[a,b,g]
        J=vals.pop(j)+y
        m.ge(gamma*H-J,gamma*J-H)
        m.group('width',[[A*L-C*(d-L)-(vals[1]-vals[0]) for L,d in ((H,J),(J,H))] for A,C in curves])
    for tag in ['10/','11/']:
        v,j,s,t=[at(m,tag+x) for x in ('V','J','S','W')]
        m.ge(r*v-(j-v)-p0*(s-j)-W[2]*(t-s))
        apply_cut(m,tag,'g')
    return m

def models():
    yield 'Y',ymodel()
    yield 'Z',zmodel()
    for k,j in product((0,1),range(3)):
        for sel in product((0,1),repeat=3):
            tag=''.join(map(str,sel))
            yield f'{tag}/{k}/{j}',xmodel(k,j,sel)
