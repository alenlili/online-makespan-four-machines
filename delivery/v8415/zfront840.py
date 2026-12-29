"""Further reduction using two bins at the Y crossing. """
from bridge840 import F, R, q, alpha, Row, total, System, product
from highest import plane
from itertools import combinations,permutations
r=F('.007862')
gamma=1+r
one=F(1)
def y_terms(m,w,unit,tag=''):
    v,f,s,w4=w
    a,b,c,g,Q,C=m.vs('a b c g Q C',tag)
    m.ge(f-v,s-f,w4-s,r*v-f+v-F('2.18')*(s-f)-F('2.29')*(w4-s))
    N=2*q*a-(2-R/2)*(g-a)+R/2*(b+c-2*a)
    m.ge(b-a,c-b,F('1.0024')*a-c,g-F('1.055')*a,F('1.0581')*a-g,Q-N-b+a,
         (3-q)*C-b-c-w4,a+g-w4-R*C,Q-a-b+f+s, N+F('.002049')*a-Q)
    for k in (0,1):
        L=plane(k,2)
        m.ge(L[0]*a+L[1]*b+L[3]*g-Q)
    skew=F('.0020484')*a-F('.86642')*(c-a)+N-Q
    m.ge(skew+F('.515')*(b-a),skew+F('.17')*(b-a)+F('.6')*(g-F('1.0567978')*a),
         skew+F('.0000006')*a+F('1.4')*(b-a)-F('1.5')*(g-F('1.0567978')*a))
    # For the actual Y continuation; c,d distinct from the initial old loads.
    return a-q*C,C-a+s

def pack(m,Z,U,Y,ranks=False):
    C,D=Y
    m.group('slots', [[C-u,D-v-U] for i,u in enumerate(Z) for j,v in enumerate(Z) if i!=j])
def pair(m,vals,Q):
    a,b,c,d=vals
    E=a+d-R/4*(a+b+c+d)
    m.group('pairU',[[Q-2*a+2*E-b+a],[Q-F('1.50')*a],[Q-(1+F(68,93)/alpha)*a+E]])
def order(m,H,w,tight=True):
    v,f,s,t=w
    m.ge(*(x-v for x in H),*(t-x for x in H))
    m.ge(*(H[i]+H[j]-v-f for i,j in combinations(range(4),2) if tight or j>=2))
    m.ge(*(H[i]+H[j]+H[-1]-v-f-s for i,j in combinations(range(3),2) if tight or j>=2))
    m.ge(sum(w,Row())-sum(H,Row()))
    if tight:
        m.group('min',[[v-x]+[y-f for j,y in enumerate(H) if i!=j] for i,x in enumerate(H)])
    else:m.group('min',[[v-x] for x in H])
def init(m):
    m.names,m.tags,m.rows,m.groups=[],[],[],[]
class Z(System):
    # Conditions assuming Z2 has not used the new low gate. M2 and K absent.
    def __init__(self,j,act,mode='final',low=F('.19')):
        init(self)
        W=self.vs("V J S W")
        v,f,s,t=W
        Y=y_terms(self,W,v)
        a,b,c,d,g,h,Q=self.vs('aU bU cU dU gZ rZ QU')
        H=self.vs('H1 H2 H3 H4')
        L,J,M,N=H
        e,u=(b,c) if j==1 else (c,b)
        A=h if act==1 else u
        B=u if act==1 else h
        Z=[L-e,J-a,M-A,N-B]
        self.ge(b-a,c-b,d-c,g-d,h-g,F('.285')*L-g,F('.305')*v-h,
             (1-q)*v+(1-R/4)*(t-v)-B,
             (1 if j==2 else -1)*(Z[0]-F('3.17')*d))
        self.group('M2',[[alpha*L-Z[1]-g],[F('2.72')*a-Z[1]]])
        if j==2:
            self.ge(g-low*L)
            self.group('A2',([[F('.19')*L-a]] if act!=2 else [])+[[g-F('.24')*L],[g-F('1.11')*a]])
        if act==1:
            self.ge(alpha*(u+Z[2])-L,alpha*(u+Z[2])-J,Z[2]-F('2.72')*u)
        elif act==2:
            self.ge(a-F('.19')*L)
            if j==2:self.ge(F('.215')*L-a)
        else:self.ge(F('2.72')*u-Z[2])
        order(self,H,W)
        self.Z=Z
        self.Y=Y
        self.W=W
        self.ge(*(x+Z[-1]-R/4*total(H) for x in H[:3]))
        if mode=='wide':
            self.ge(d-F('1.11')*a)
            self.group('short',[[Y[0]-x] for x in Z])
        elif mode=='small':
            self.ge(F('.1')*v-a)
            self.group('short',[[Y[0]-x] for x in Z])
        elif mode=='fit':
            self.ge(F('1.11')*a-d)
            self.group('fit',[[Y[0]-x-F(7,12)*a] for x in Z])
        else:
            self.ge(F('1.11')*a-d)
            pair(self,[a,b,c,d],Q)
            pack(self,Z,Q,Y)

class ZA(System):
    def __init__(self,mode='final',low=F('.19'),high=F('.24'),large=False):
        init(self)
        W=self.vs("V J S W")
        v,f,s,t=W
        Y=y_terms(self,W,v)
        a,b,c,d,g,Q=self.vs('aU bU cU dU gZ QU')
        H=self.vs('H1 H2 H3 H4')
        L,J,M,N=H
        self.ge(b-a,c-b,d-c,g-d,high*L-g,a-low*L,L-F('4.17')*c)
        if not large:self.ge(F('1.11')*a-g)
        # One low is boosted to g. A2,A3 choices unknown. H1 comes from c.
        self.group('relative',[[alpha*L-J+z-g,alpha*(J-z+a)-L] for z in (a,b,g)])
        self.ge((alpha-1/alpha)*L-g+a)
        self.ge((1-q)*v+(1-R/4)*(t-v)-a)
        order(self,H,W,False)
        # Every Z is >=v-g and all but one are >=v-c.
        X=v-g;Z=v-c
        self.Y=Y
        if mode=='fit':self.ge(Y[0]-X-F(7,12)*a)
        elif mode=='wide':self.ge(g-F('1.11')*a,Y[0]-X)
        elif mode=='small':self.ge(F('.1')*L-a,Y[0]-X)
        else:
            pair(self,[a,b,c,g],Q)
            self.group('slot',[[Y[0]-X,Y[1]-Z-Q],[Y[0]-Z,Y[1]-X-Q]])

def details(m):
    at=lambda name:Row({m.names.index(name):1})
    a,b,c,d,g,Q=map(at,'aU bU cU dU gZ QU'.split())
    L,J,M,N=map(at,'H1 H2 H3 H4'.split())
    v,f,s,t=map(at,'V J S W'.split())
    Y=m.Y
    m.ge(*(x+k-v-f for x in [L,J] for k in [M,N]),M+N-v-f)
    m.group('oldloads',[[alpha*L-J+z-g,alpha*(J-z+a)-L, Y[0]-p,Y[1]-r-Q,(1-q)*v+(1-R/4)*(t-v)-l]
              for z,k,l in permutations([a,b,g]) for p,r in permutations([L-c,J-z,M-k,N-l],2)])
    m.ge(*(x-v for x in [L,J,M,N]))
    return m
