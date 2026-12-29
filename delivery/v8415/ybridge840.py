"""Projection from three shared Y decisions with growth on both levels."""
from bridge840 import F,System,q,R,root,verify,json,sys,Row
from highest import plane
from itertools import permutations,combinations
class YProject(System):
    def __init__(self,weights,limit=F('.007862'),detail=0):
        self.names,self.rows,self.groups,self.tags=[],[],[],[]
        x,y,z,w,t,u,v=self.vs("W1 W2 W3 W4 y1 y21 y22")
        self.ge(y-x,z-y,w-z,x-F('.96')*w)
        self.ge(weights[0]*(y-x)+weights[1]*(z-y)+weights[2]*(w-z)-limit*x)
        for name,lots in zip(('10','12','20','21'),[(y,x,z,u),(y,z,x,u),(z,x,y,v),(z,y,x,v)]):
            i,j,k,p=lots
            s,a,b,c,d,Q=self.vs('y3 a b c d Q',name+'/')
            H=(t+i,p+j,s+k)
            # D can have raised the highest of the first three.
            self.ge(b-a,c-b,F('1.0024')*a-c,d-F('1.055')*a,F('1.0581')*a-d,
                    a+d-w-R/4*(a+b+c+d))
            self.ge(*(h-a for h in H),*(c-h for h in H),
                    *(h+g-a-b for h,g in combinations(H,2)))
            self.group(name+'/rank', [[a-g,b-h] for g,h,_ in permutations(H)])
            self.group(name+'/pair', [[Q-g-h] for g,h in combinations((t,p,s),2)])
            for u0 in (0,1):
                ray=plane(u0,2)
                self.ge(ray[0]*a+ray[1]*b+ray[3]*d-Q)
            if detail:
                gain=Q-2*q*a+(2-R/2)*(d-a)-R/2*(b+c-2*a)
                U=F('.0020484')*a-F('.86642')*(c-a)-gain
                E=d-F('1.0567978')*a
                self.ge(U+F('.515')*(b-a),U+F('.17')*(b-a)+F('.6')*E,
                        U+F('.0000006')*a+F('1.4')*(b-a)-F('1.5')*E)
W=(1,F('2.18'),F('2.29'))
V=(1,2,2)
