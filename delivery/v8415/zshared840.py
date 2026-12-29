"""Joint second and third answers at the Z layer. """
from zfront840 import *
U0=F('.1915')

def triple(m,H,unit):
    for k in range(3):
        m.ge(r*unit+total(H)-3*H[k])
    for k,j in permutations(range(3),2):
        m.ge(r*unit+H[k]-H[j])

def zmass(m,X,H,W):
    v,f,s,t=W
    # Here H are after AH, prior to D. Both D and H only enlarge the current maximum.
    order(m,H,W)
    triple(m,H[:3],v)
    m.ge(*(x+X[3]-R/4*total(H) for x in H[:3]))
    m.ge((1-q)*v+(1-R/4)*(t-v)-H[3]+X[3])
    m.ge(*(r*v+H[k]-H[j] for k,j in permutations(range(4),2)))
    # Exact given the first and second minima.
    m.group('secondH',[[v+f-x-y] for x,y in combinations(H,2)])
    m.group('thirdH',[[v+f+s-x-y-H[3]] for x,y in combinations(H[:3],2)]+[[H[3]-i for i in H[:3]]])

def relaxpack(m,X,Q,Y,label,case=0):
    A,B=Y
    if case==0:pack(m,X,Q,Y);return
    small,pair=m.vs('z0 z01',label)
    m.ge(*(i-small for i in X),*(i+j-pair for i,j in combinations(X,2)))
    m.ge(A-small,B-Q-small,A+B-Q-pair)
    m.group('minpairZ',[[pair-i-j] for i,j in combinations(X,2)])
    m.group('minZ',[[small-i] for i in X])
    m.group('other',[ [A+small-pair],[B-Q+small-pair]])

class ZJoint(System):
    def __init__(self,paths=(0,1,2),goal='full',strict=1,maxgap=F('.01175'),rank=1):
        init(self)
        L,a,b,c,g,Q,y=self.vs("H aU bU cU gU QU y")
        self.ge(b-a,c-b,g-c,U0*L-g,gamma*L-y-g,gamma*(a+y)-L)
        if maxgap:self.ge(maxgap*L-g+a)
        if goal=='large':self.ge(g-a-F('.01175')*L)
        if goal not in ('large','small','wide'):
            self.ge(F('1.11')*a-g,a-F('.10')*L)
            pair(self,(a,b,c,g),Q)
        if goal=='wide':self.ge(g-F('1.11')*a)
        if goal=='small':self.ge(F('.10')*L-a)
        for j in paths:
            low=[a,b,g]
            e=low.pop(j)
            J=e+y
            uplift,rise,z=self.vs('E F z',str(j)+'/')
            A,B=L+uplift,J+rise
            self.ge(gamma*L-A,gamma*L-B)
            self.group('AH',[[L-J,-rise],[J-L,-uplift]])
            for k in range(2):
                t=str(j)+str(k)+'/'
                M=z+low[k]
                if goal=='large':
                    triple(self,(A,B,M),M)
                    triple(self,(A,B,M),L)
                    continue
                X=[L-c,y,z,self.v(t+'x4')]
                H=[A,B,M,X[3]+low[1-k]]
                W=self.vs('V J S W',t)
                Y=y_terms(self,W,L,t)
                self.ge(L-W[0],J-W[0])
                zmass(self,X,H,W)
                if goal in ('wide','small'):
                    self.ge(Y[0]-W[0]+g)
                elif goal=='fit':self.ge(Y[0]-W[0]+g-F(7,12)*a)
                else:
                    # Easy sorted bounds. The shortest Z can take g and the next c.
                    self.ge(Y[0]-W[0]+g,Y[1]-Q-W[0]+g,Y[0]+Y[1]-Q-2*W[0]+g+c)
                    if strict:relaxpack(self,X,Q,Y,t,strict-1)
                    if rank:
                        self.ge(*(i+u-W[0]-W[1] for i,u in combinations(H,2)))
