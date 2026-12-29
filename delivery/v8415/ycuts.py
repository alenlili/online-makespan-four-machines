"""Linear disjunctions for the four X jobs and the final decisions.

Variables 0..4 encode the initial a,b,c,d and the shortest old pair Q.
The remaining coordinates are existential and bounded by 100a.
"""
from fractions import Fraction as F
from itertools import combinations


class Row(dict):
    def __add__(self, other):
        out = Row(self)
        for i, c in other.items():
            out[i] = out.get(i, 0) + c
            if not out[i]:
                del out[i]
        return out

    def __rmul__(self, scale):
        return Row((i,scale*c) for i,c in self.items() if scale*c)

    def __sub__(self, other):
        return self + (-1)*other

    def __neg__(self):
        return (-1)*self

    def dot(self, value):
        return sum(c*value[i] for i,c in self.items())


def total(items):
    return sum(items, Row())


class System:
    def __init__(self, ratio, branches=(0,1), jump=1, exact=True, gate=True,
                 alpha=F("1.0102")):
        self.names = []
        self.rows = []
        self.groups = []
        self.tags = []
        self.q = q = ratio-1
        self.exact = exact
        R = ratio
        a,b,c,d,Q = self.vs("a b c d Q")
        self.input = a,b,c,d,Q
        self.jump = jump
        first, rem = (b,c) if jump==1 else (c,b)
        x1,x2,x3 = self.vs("x1 x2 x3")
        if gate:
            self.ge((1 if jump==1 else -1)*(F('3.17')*d-x1))
        H1,H2 = first+x1, a+x2
        self.ge(alpha*H1-H2-(d-a), alpha*H2-H1,
                alpha*H1-rem-x3, alpha*H2-rem-x3,
                alpha*(rem+x3)-H1, alpha*(rem+x3)-H2)
        for branch in branches:
            name = str(branch)+'/'
            x4 = self.v(name+"x4")
            h3,h4 = (d,rem) if branch==0 else (rem,d)
            if branch==2:
                third=self.v(name+"x3")
                X=[x1,x2,third,x4]
                H=[H1,x2+d,third+a,x4+rem]
            else:
                X = [x1,x2,x3,x4]
                H = [H1,H2,x3+h3,x4+h4]
            self.add_terminal(name,X,H,alpha)

    def add_terminal(self,name,X,H,alpha,plain=True):
            q=self.q
            R=q+1
            a,b,c,d,Q=self.input
            x4=X[-1]
            exact=self.exact
            T = total(H)
            self.ge(*(4*(h+x4)-R*T for h in H[:3]))
            v,f,s,w,x,z,t = self.vs("v f s w x z t",name)
            A = [v,f,s,w]
            self.eq(total(A)-T)
            self.ge(f-v,s-f,w-s,alpha*v-w)
            self.ge(*(h-v for h in H), *(w-h for h in H))
            self.ge(*(h+j-v-f for h,j in combinations(H,2)))
            if plain:
                self.ge(x-v+d, x+z-v-f+c+d)
            self.ge(z-x,
                    *(u-x for u in X), *(u+l-x-z for u,l in combinations(X,2)))
            self.group(name+"minX", [[x-i] for i in X])
            self.group(name+"pairX", [[x+z-i-j] for i,j in combinations(X,2)])
            if exact:
                self.group(name+"minH", [[v-i] for i in H])
                self.group(name+"maxH", [[i-w] for i in H])
                self.group(name+"pairH", [[v+f-i-j] for i,j in combinations(H,2)])
            for i in range(3):
                h = A[i]
                u,l,_ = A[:i]+A[i+1:]
                prefix = name+str(i)
                y,m = self.vs("y m", prefix+'/')
                U,V,M = y+u,y+l,t+h
                self.ge(M-U, M-m,V-m,m-U,10*y-3*T,4*T-5*y)
                for branch2,mu,k,short in [(0,U,l,U-l),(1,m,u,y)]:
                    code = prefix+str(branch2)
                    r = mu-k
                    S = T+t+y+r
                    p = self.v(code+"/minP")
                    self.ge((9+q)*mu-4*q*S,
                            3*mu-q*S-(3-q)*x,
                            (3+q)*mu-q*S-q*R*(p+x+Q),
                            mu-x-q*(p+z+Q),
                            p-F("2.12")*w, t-p, short-p,
                            p-mu+s, q*(s+f)-(2*q-1)*mu)
                    self.group(code+"minP", [[p-t],[p-short]])
                    self.group(code+"pack", [[(3+q)*mu-q*S-q*R*(p+z+Q)],
                                  [3*mu-q*S-(3-q)*z, mu-z-q*(p+x+Q)]])
                    pair = (mu-q*(t+r), mu-q*(y+r)) if branch2==0 else (
                            mu-q*(t+y), mu-q*(y+r))
                    self.group(code+"pair",[[v] for v in pair])

    def v(self,name):
        self.names.append(name)
        return Row({len(self.names)-1:1})

    def vs(self,text,prefix=''):
        return [self.v(prefix+s) for s in text.split()]

    def ge(self,*rows):
        self.rows.extend(rows)

    def eq(self,row):
        self.ge(row,-row)

    def group(self,tag,choices):
        self.tags.append(tag)
        self.groups.append(choices)

    def enumerate_rows(self):
        rows = list(self.rows)
        groups = []
        for choices in self.groups:
            group = []
            for alt in choices:
                group.append(list(range(len(rows),len(rows)+len(alt))))
                rows.extend(alt)
            groups.append(group)
        return rows,groups
