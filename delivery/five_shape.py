"""Five continuations under d <= q OPT_3, and realizable load profiles.
Exact arithmetic. See five_shape.md for the scope and the proof.
"""
from five_projection import Affine, Five, F, combinations, exact_packs, interval

def constants(q):
    q=F(q)
    assert F('.7328')<=q<=F('.733')
    L=4*q/(9-11*q)
    U=2*q/(2*q-1)
    p=1+1/L
    s=1/p
    ell=1/q-1
    H=3/(p-ell)
    gap=(p-s)*(H-L)
    beta=(p-s)/(p-ell)
    return L,U,p,s,ell,H,gap,beta

def limiting_first(q,delta):
    L,U,p,s,ell,H,gap,beta=constants(q)
    delta=F(delta)
    assert 0<=delta<gap
    J=s*(H+1)+(gap-delta)/3
    t=H-1
    return t,[t-delta,J-1+delta,J-1+delta]

class Shape(Five):
    def __init__(self,loads,q):
        self.loads=sorted(map(F,loads))
        self.q=F(q)
        assert len(self.loads)==4 and self.loads[0]>=0 and self.loads[-1]>0
        self.unit=self.loads[-1]
        constants(self.q)

    def core(self,i,j,which):
        A=self.loads.copy()
        h=A.pop(i)
        b=A.pop(j)
        k=A[0]
        t=Affine(t=F(1));y=Affine(y=F(1))
        m=h+t if which else b+y
        r=m-k
        R=1+self.q
        S=sum(self.loads)+t+y+r
        return [m-F("3.12")*self.unit,t,y],[(R*S-4*m)/(4-R)],[3*m/self.q-S],m,(t,y,r)

    def exact(self,jobs):
        """For an actual history. Check d <= q OPT_3 separately."""
        assert sum(jobs)==sum(self.loads)
        options=list(exact_packs(jobs,self.unit))
        return self.project(lambda i,j:self.branches(i,j,options))

    def relaxed(self,i,j,pair):
        rows=[]
        for which in (0,1):
            pos,lo,hi,m,P=self.core(i,j,which)
            u,v=pair
            rows+=pos+[hi[0]-lo[0],m-self.q*(P[u]+P[v])]
        return list(dict.fromkeys(rows))

    def profiles(self):
        return self.project(lambda i,j:[self.relaxed(i,j,pair) for pair in combinations(range(3),2)])

    def faces(self):
        a,b,c,d=self.loads
        L,U,p,s,ell,H,gap,beta=constants(self.q)
        t=L*d+(c-a)/(p-s)-b
        return (a+b+ell*(b+t)-s*(b+t+d),
                b+c+ell*(a+c)-(1-ell*ell)*(c+t))

    def direct(self,boundary=False):
        if boundary:
            if min(self.faces())<0:return None
        elif min(self.faces())<=0:return None
        a,b,c,d=self.loads
        L,U,p,s,ell,H,gap,beta=constants(self.q)
        t0=L*d+(c-a)/(p-s)-b
        step=F(0) if boundary else d/100
        while True:
            t=t0+step
            Y=[]
            for i,(h,u,v) in enumerate(((a,b,c),(b,a,c),(c,a,b))):
                H=h+t
                lo=s*(H+d)
                hi=min(H,p*H-d-(v-u))
                if i==0:
                    hi=min(hi,(2*b+ell*(c-b))/(1-ell),ell*H+2*b)
                else:
                    lo=max(lo,(H-b-c)/ell)
                    hi=min(hi,ell*H+a+h)
                if boundary:assert lo<=hi
                elif lo>=hi:break
                Y.append((lo+hi)/2-u)
            if len(Y)==3:return t,Y
            step/=2

    def choose(self):
        _,t_set=self.profiles()
        if not t_set:return None
        t=sum(t_set[0])/2
        Y=[]
        for i in range(3):
            for l in combinations(range(3),2):
                for r in combinations(range(3),2):
                    cuts=self.relaxed(i,0,l)+self.relaxed(i,1,r)
                    ans=interval(cuts,'y',t)
                    if ans:break
                if ans:break
            assert ans
            Y.append(sum(ans)/2)
        return t,Y

    def realize(self,t,Y,boundary=False):
        """Construct one common safe history and the two integral assignments per reply."""
        d=self.unit
        t=F(t);Y=list(map(F,Y));q=self.q
        p=d*F('.7')
        T=sum(self.loads)
        mass=T-4*p
        assert mass>0
        cuts={F(0),mass}
        def split(lengths):
            assert sum(lengths)==mass and min(lengths)>=0
            line=[sum(lengths[:i]) for i in range(1,len(lengths))]
            cuts.update(line)
            return line
        def proportional(caps):
            if boundary:assert min(caps)>=0 and sum(caps)>=mass
            else:assert min(caps)>0 and sum(caps)>mass
            return split([v*mass/sum(caps) for v in caps])
        before=split([v-p for v in self.loads])
        out=[]
        for i in range(3):
            y=Y[i]
            for j in (0,1):
                m,r=self.sizes(i,j,t,y)
                S=T+t+y+r
                R=1+q
                lo=(R*S-4*m)/(4-R)
                hi=3*m/q-S
                if boundary:assert lo<=hi
                else:assert lo<hi
                e=(lo+hi)/2
                P=[t,y,r]
                u,v=sorted(range(3),key=P.__getitem__)[:2]
                s=3-u-v
                B=proportional([(m+e)/R-p-u for u in P+[e]])
                C=proportional([m/q-P[u]-P[v],m/q-P[s]-2*p,m/q-e-2*p])
                out.append((r,e,m/q,s,B,C))
        marks=sorted(cuts)
        J=[p]*4+[b-a for a,b in zip(marks,marks[1:])]
        assert 4<len(J)<=38 and min(J)>0
        def word(base,breaks):
            return base+''.join(str(sum(u<=v for u in breaks))for v in marks[:-1])
        decisions=[]
        for r,e,cap,s,B,C in out:
            c=word('1122',C)
            old=[sum(u for u,a in zip(J,c,strict=True)if a==k)for k in '012']
            P=[t,Y[len(decisions)//2],r]
            z=max(old[0]+sum(P)-P[s],old[1]+P[s],old[2]+e)
            if boundary:assert z<=cap
            else:assert z<cap
            decisions.append([r,e,z,word('0123',B),c,s])
        return J,word('0123',before),[t,Y,decisions]

def guard_first(A,q,t):
    z=Shape(A,q)
    a,b,c,d=z.loads
    L,U,p,s,ell,H,gap,beta=constants(q)
    f,g=z.faces()
    if min(f,g)>0:raise ValueError('the two-face guard does not cover these loads')
    return 1 if F(t)<=L*d+(c-a)/(p-s)-b or f<=0 else 2

def passes(A,q,i,j,t,y):
    B=sorted(map(F,A))
    q,t,y=map(F,(q,t,y))
    h=B.pop(i);u=B.pop(j)
    m=min(h+t,u+y)
    r=m-B[0]
    S=sum(A)+t+y+r
    return r>0 and (9+q)*m>4*q*S and q*min(t+y,t+r,y+r)<m

def guard_second(A,q,i,t,y):
    for j in range(2):
        if not passes(A,q,i,j,t,y):return j
    raise ValueError('uncovered first answer')

class Guard:
    """Use on a safe history satisfying d <= q OPT_3 and one nonpositive face."""
    def __init__(self,A,q):
        self.A=list(map(F,A))
        self.q=F(q)
        if min(Shape(A,q).faces())>0:raise ValueError('outside guarded region')
        self.left=sorted(range(4),key=self.A.__getitem__)
        self.loads=self.A.copy()
        self.P=[]
    def first(self,x):return guard_first(self.A,self.q,x)
    def second(self,x):return guard_second(self.A,self.q,self.i,self.P[0],x)
    def repeat(self,j,x):return 4*(self.loads[j]+x)<=(1+self.q)*(sum(self.loads)+x)
    def push(self,x):
        x=F(x)
        if x<=0 or len(self.P)>=5:raise ValueError('expected a positive job, horizon five')
        if not self.P:
            self.i=self.first(x)
            j=self.left.pop(self.i)
        elif len(self.P)==1:
            self.j=self.second(x)
            j=self.left.pop(self.j)
        elif len(self.P)==2:j=self.left.pop(0)
        elif len(self.P)==3:
            w=self.left[0]
            j=min((a for a in range(4)if a!=w),key=self.loads.__getitem__)
            if not self.repeat(j,x):j=w
        else:j=min(range(4),key=self.loads.__getitem__)
        self.P.append(x)
        self.loads[j]+=x
        return j
