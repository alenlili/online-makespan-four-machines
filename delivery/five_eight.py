"""Six replies with four old X and four old Y jobs, plus unspecified smaller work."""
from five_shape import Shape,F,constants,Guard
from five_projection import interval,combinations,union,intersection
from math import lcm,gcd
from shared_fill import Builder

def integers(rows):
    out={}
    for w in rows:
        r=lcm(w.c.denominator,w.t.denominator,w.y.denominator)
        a,b,c=[int(v*r)for v in (w.t,w.y,w.c)]
        k=gcd(a,b,c) or 1
        out[a//k,b//k,c//k]=0
    return list(out)

def project2(rows):
    lower=[];upper=[];flat=[]
    for a,b,c in rows:
        if b>0:lower.append((a,b,c))
        elif b<0:upper.append((a,b,c))
        else:flat.append((a,c))
    flat.extend((b*x-y*a,b*z-y*c) for a,b,c in lower for x,y,z in upper)
    lo,ld=0,1;hi,hd=1,0
    for a,c in flat:
        if a>0:
            if -c*ld>a*lo:lo,ld=-c,a
        elif a<0:
            if c*hd<(-a)*hi:hi,hd=c,-a
        elif c<=0:return None
        if hd and hi*ld<=lo*hd:return None
    assert hd
    return F(lo,ld),F(hi,hd)

class Eight(Shape):
    def __init__(self,A,q,X,Y):
        super().__init__(A,q)
        self.X=sorted(map(F,X));self.Y=sorted(map(F,Y))
        d=self.unit
        assert len(X)==len(Y)==4
        assert F('.72')*d<=self.X[0]<=self.X[3]<=F('.80')*d
        assert F('.10')*d<=self.Y[0]<=self.Y[3]<=F('.17')*d
        self.Q=self.Y[0]+self.Y[1]

    def compact(self,i,j,pair,I,pos):
        q=self.q;R=1+q
        out=[]
        for w in (0,1):
            positive,low,high,m,P=self.core(i,j,w)
            low.append(R*(P[pos]+self.X[1-I]+self.Q)-m)
            high.append((m-R*self.X[I])/q)
            a,b=pair
            out.extend(positive+[m-q*(P[a]+P[b])])
            out.extend(h-l for h in high for l in low)
        return list(dict.fromkeys(out))

    def options(self,i,j):
        # Each pair, individual choice of the X facing e, and position carrying
        # the two smallest Y jobs. No ordering assumption on t,y,r is needed.
        for pair in combinations(range(3),2):
            for I in range(1+(self.X[0]!=self.X[1])):
                for pos in range(3):
                    rows=self.compact(i,j,pair,I,pos)
                    if project2(integers(rows)):yield rows

    def profiles(self):
        out=[]
        for i in range(3):
            if i and self.loads[i]==self.loads[i-1]:
                out.append(out[-1])
                continue
            a=[integers(row)for row in self.options(i,0)]
            b=[integers(row)for row in self.options(i,1)]
            vals={p for l in a for r in b if (p:=project2(l+r))}
            out.append(union(vals))
        return out,intersection(intersection(out[0],out[1]),out[2])

    def slots(self,i,j,t,y,boundary=False):
        m,r=self.sizes(i,j,t,y)
        q=self.q;R=1+q
        S=sum(self.loads)+t+y+r
        P=[t,y,r]
        pos=min(range(3),key=P.__getitem__)
        solo=max(range(3),key=P.__getitem__)
        if m<=F('3.12')*self.unit or min(P)<=0:return
        if m<q*(sum(P)-P[solo]) or (not boundary and m==q*(sum(P)-P[solo])):return
        for I in (0,1):
            K=self.X[I];M=P[pos]+self.X[1-I]+self.Q
            lo=max((R*S-4*m)/(4-R),R*M-m)
            hi=min(3*m/q-S,(m-R*K)/q)
            if lo<hi or (boundary and lo==hi):
                return m,P,(lo+hi)/2,solo,I,pos

    def realize(self,t,Y,boundary=False):
        bld=Builder(self.loads,self.X+self.Y,'01230123',boundary)
        for i in range(3):
            for j in (0,1):
                record=self.slots(i,j,t,Y[i],boundary)
                assert record
                m,P,e,solo,I,pos=record
                u,v=[str(k) for k in range(3) if k!=pos]
                top=['3',str(pos)] if I==0 else [str(pos),'3']
                word=''.join(top)+u+v+str(pos)*2+u+v
                bld.add(m,self.q,P,e,solo,word,'11221112')
        doc=bld.finish(t,Y,maxpart=self.Y[0])
        assert len(doc[0])<=46 and sorted(doc[0])[-8:]==self.Y+self.X
        return doc

    def choose(self):
        _,accepted=self.profiles()
        if not accepted:return None
        t=sum(accepted[0])/2
        out=[]
        for i in range(3):
            a=[interval(x,'y',t)for x in self.options(i,0)]
            b=[interval(x,'y',t)for x in self.options(i,1)]
            out.append(next((max(x[0],y[0])+min(x[1],y[1]))/2 for x in a for y in b
                            if x and y and max(x[0],y[0])<min(x[1],y[1])))
        return t,out
    def direct(self,boundary=False):
        if not boundary:return self.choose()
        if self.loads[0]!=self.unit:raise ValueError('closed direct formula requires equal loads')
        return self.equal(True)

    def equal(self,boundary=False):
        d=self.unit
        assert self.loads[0]==d
        q=self.q
        L,U,_,_,_,_,_,_=constants(q)
        for i in (0,1):
            x=self.X[i];z=self.X[1-i]+self.Q
            m=max(L*d,(q*d+(3-q)*x)/(3-3*q),
                  q*((1+q)*z-q*d)/(3-3*q-q*q),
                  (x+q*(z-d))/(1-q))
            if m<U*d or (boundary and m==U*d):
                t=(m+U*d)/2-d
                return t,[t]*3
        return None

class GuardEight(Guard):
    """Use only the four loads and the top eight lengths at the given history."""
    def __init__(self,A,q,X,Y):
        self.model=Eight(A,q,X,Y)
        self.regions,ok=self.model.profiles()
        if ok:raise ValueError('outside guarded region')
        self.A=list(map(F,A))
        self.q=F(q)
        self.left=sorted(range(4),key=self.A.__getitem__)
        self.loads=self.A.copy()
        self.P=[]
    def first(self,x):
        return next(i for i,L in enumerate(self.regions)
                    if all(not (a<x<b)for a,b in L))
    def second(self,x):
        return next(j for j in (0,1)
                    if not self.model.slots(self.i,j,self.P[0],x))
    def repeat(self,j,x):
        if super().repeat(j,x):return True
        u,v=self.model.X[:2]
        g=min(self.P)
        p=min(g,x)
        Q=self.model.Q
        price=min(2*p,p+2*u,x+u+self.model.Y[0],
                  max(x+u,g+v+Q),max(x+v,g+u+Q))
        return self.loads[j]+x<=(1+self.q)*price
