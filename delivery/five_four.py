"""Five-job envelope when the four largest old lengths are specified."""
from five_shape import Shape,constants,F,Guard
class Four(Shape):
    def __init__(self,A,q,X):
        super().__init__(A,q)
        self.X=sorted(map(F,X))
        d=self.unit
        assert len(X)==4 and F('.685')*d<=self.X[0]<=self.X[3]<=F('.85')*d
        L,U,p,s,ell,*_=constants(self.q)
        self.ell=ell
        self.rails=[(p,d),(1+3*ell,d+(3-self.q)*self.X[0]/self.q)]
        a,b,c,d=self.loads
        self.t0=max(self.least(c-a)-b,self.least(c-b)-a)

    def phi(self,H):
        return min(p*H-r for p,r in self.rails)

    def psi(self,H):
        return max((H+r)/p for p,r in self.rails)

    def least(self,D):
        return max((D+r+u/h)/(p-1/h) for p,r in self.rails for h,u in self.rails)

    def faces(self):
        a,b,c,d=self.loads
        H=b+self.t0
        l=self.ell
        return a+b+l*H-self.psi(H),b+c+l*(a+c)-(1-l*l)*(c+self.t0)

    def relaxed(self,i,j,pair):
        rows=super().relaxed(i,j,pair)
        q=self.q
        for which in (0,1):
            pos,lo,hi,m,P=self.core(i,j,which)
            S=sum(self.loads)+P[0]+P[1]+P[2]
            rows.append(3*m-q*S-(3-q)*self.X[0])
        return rows

    def direct(self,boundary=False):
        if boundary:
            if min(self.faces())<0:return None
        elif min(self.faces())<=0:return None
        a,b,c,d=self.loads
        step=F(0) if boundary else d/100
        ell=self.ell
        while True:
            t=self.t0+step
            Y=[]
            for i,(h,u,v) in enumerate(((a,b,c),(b,a,c),(c,a,b))):
                H=h+t
                lo=self.psi(H)
                hi=min(H,self.phi(H)-(v-u))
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

    def realize(self,t,Y,boundary=False):
        from shared_fill import Builder
        bld=Builder(self.loads,self.X,'0123',boundary)
        q=self.q
        for i in range(3):
            y=Y[i]
            for j in (0,1):
                m,r=self.sizes(i,j,t,y)
                S=sum(self.loads)+t+y+r
                R=1+q
                lo=(R*S-4*m)/(4-R)
                hi=min(3*m/q-S,(m-R*self.X[0])/q)
                e=(lo+hi)/2
                P=[t,y,r]
                solo=max(range(3),key=P.__getitem__)
                bld.add(m,q,P,e,solo,'3012','1122')
        return bld.finish(t,Y)

    def first(self,t):
        f,g=self.faces()
        if min(f,g)>0:raise ValueError('uncovered profile')
        a,b,c,d=self.loads
        if t<=self.least(c-b)-a:return 0
        return 1 if t<=self.t0 or f<=0 else 2

    def second(self,i,t,y):
        from five_shape import passes
        for j in (0,1):
            m,r=self.sizes(i,j,t,y)
            S=sum(self.loads)+t+y+r
            if (not passes(self.loads,self.q,i,j,t,y)
                or 3*m<=self.q*S+(3-self.q)*self.X[0]):return j
        raise ValueError('uncovered first answer')

class GuardFour(Guard):
    def __init__(self,A,q,X):
        self.model=Four(A,q,X)
        self.A=list(map(F,A))
        self.q=F(q)
        if min(self.model.faces())>0:raise ValueError('outside guarded region')
        self.left=sorted(range(4),key=self.A.__getitem__)
        self.loads=self.A.copy()
        self.P=[]
    def first(self,x):return self.model.first(x)
    def second(self,x):return self.model.second(self.i,self.P[0],x)
    def repeat(self,j,x):
        if super().repeat(j,x):return True
        p=min(self.P+[x])
        u=self.model.X[0]
        # If two new jobs must share a bin, or some bin gets two of the four
        # old jobs, the first two alternatives apply. Otherwise e pairs with X.
        price=min(2*p,p+2*u,x+u)
        return self.loads[j]+x<=(1+self.q)*price
