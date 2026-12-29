"""Two X3 choices after a first or second rank decision."""
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import sys,json
root=Path(__file__).resolve().parent
path=root/"docs"
from ycuts import System,Row,total
from highest import R,q,alpha,verify
gate1,gate2,gate3=F('.185'),F('.240'),F('1.11')

def pair_lower(m):
    a,b,c,d,Q=m.input
    E=a+d-R/4*(a+b+c+d)
    N=2*(a-E)
    m.group('pairY',[
        [Q-N-(b-a)],
        [Q-F('1.5')*a],
        [Q-(1+F(68,93)/alpha)*a+E]
    ])

class Ordinary(System):
    def __init__(self,start=2,third='H',options='old',target=True,cut='any'):
        self.names,self.rows,self.tags,self.groups=[],[],[],[]
        self.input=self.vs('a b c d Q')
        self.q=q;self.exact=True
        a,b,c,d,Q=self.input
        self.ge(b-a,c-b,d-c,F('1.11')*a-d,Q)
        pair_lower(self)
        g,r,x,y,z,p=self.vs('g r x1 x2 x3 x4')
        k,u=(b,c) if start==1 else (c,b)
        H=x+k;J=y+a
        self.ge(g-d,r-g, alpha*H-J,alpha*J-H)
        self.ge((1 if start==2 else -1)*(x-F('3.17')*d))
        self.group('M2',[[alpha*H-y-g],[F('2.72')*a-y]])
        # g is the maximum low at X2, r at X3. X3->X4 increases an old maximum.
        lo,hi=self.vs('C D')
        self.ge(H-lo,J-lo,hi-H,hi-J)
        self.eq(hi+lo-H-J)
        self.group('D',[[lo-H],[lo-J]])
        if third=='H':
            T=z+r;U=p+u
            self.ge(z-F('2.72')*u,z-F('.7')*lo,u+z-(1/alpha)*hi,alpha*lo-u-z,
                    F('.34')*hi-r)
        else:
            T=z+u;U=p+r
            if third=='L':self.ge(F('2.72')*u-z)
        X=[x,y,z,p]
        if options=='old':
            good=[
                a-F('.21')*hi,F('.22')*hi-u,
                689617*hi+290266*lo-1000000*z-254347*u-650823*r,
                807225*hi+152618*lo-1000000*z-449629*u-377794*r,
                100000000*hi+33856443*Q-16657340*lo-86627609*(u+z)-33856443*r]
            if third=='H':self.group('steer',[[-i] for i in good])
            if third=='M':self.ge(*good)
        heights=[H,J,T,U]
        extras=self.vs('eh ej et')
        self.group('boost',[[heights[i]-heights[j] for j in range(3) if i!=j]+
                     [-extras[j] for j in range(3) if i!=j] for i in range(3)])
        HH=[heights[i]+extras[i] for i in range(3)]+[U]
        self.add_terminal('',X,HH,alpha,plain=False)
        v,f,s,w=map(lambda name:Row({self.names.index(name):1}),('v','f','s','w'))
        self.ge(*[t-v for t in heights[:3]],(1-q)*v+(1-R/4)*(w-v)-(u if third=='H' else r))
        # The minimum and next minimum remain unchanged from the three elevations to F0.
        self.ge(*[heights[i]+heights[j]-v-f for i in range(4) for j in range(i)])
        self.ge(v-F('3.32')*r,F('.285')*H-g)
        if target:
            # Fails at least one of the X2 tests.
            failures={'a':gate1*H-a,'g':g-gate2*H,'w':g-gate3*a}
            if cut=='any':self.group('gate',[[item] for item in failures.values()])
            else:self.ge(failures[cut])
def coupled(j=1,target=False):
    a=Ordinary(j,'H','all',target)
    b=Ordinary(j,'M','all',False)
    a.exact=True
    # Copy only the branch-specific continuation, coalescing all pre-X4 variables.
    shift={i:i for i in range(10)}
    for i,k in enumerate(b.names[10:],10):
        if k in ['C','D']:shift[i]=a.names.index(k)
        else:
            shift[i]=len(a.names);a.v('second/'+k)
    def convert(row):return Row({shift[i]:c for i,c in row.items()})
    for row in b.rows:
        r=convert(row)
        if r not in a.rows:a.ge(r)
    for tag,group in zip(b.tags,b.groups):
        if tag in ('pairY','M2','D'):continue
        a.group('second/'+tag,[[convert(row) for row in alt] for alt in group])
    return a

def coarse(case,sel=(0,0,0),tight=True):
    from highest import Fork, SUBTREES,assignment,add_lower
    routes=SUBTREES[2]
    m=Fork(paths=routes,insert=assignment(sel),post=False,domain=False)
    add_lower(m,routes)
    a,b,c,g,Q=m.input
    H=c+Row({5:1});y=Row({6:1})
    E=a+g-R/4*(a+b+c+g)
    m.ge(b-a,c-b,g-c,gate3*a-g,Q,
         a-gate1*H,gate2*H-g,alpha*H-y-g,alpha*(a+y)-H)
    if tight:
        m.ge( m.N+(b-a)-Q)
    if case==1:m.ge(Q-F('1.5')*a)
    elif case==2:m.ge(Q-(1+F(68,93)/alpha)*a+E)
    elif case==3:m.ge(Q-m.N-b+a,alpha*a-g)
    return m

def cert_models():
    for j in (1,2):
        m=Ordinary(j,'H','all',False)
        m.ge(gate1*(Row({7:1})+m.input[j])-m.input[0])
        yield f'{j}/small',m
        yield f'{j}/L',Ordinary(j,'L','all',False)
        yield f'{j}/joint',coupled(j,j==2)
    for sel in product((0,1),repeat=3):
        for k in (1,2,3):
            yield f'C/{"".join(map(str,sel))}/{k}',coarse(k,sel, k!=3)
