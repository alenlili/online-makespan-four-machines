from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parent.parent/'v8415'))

"""Unbounded histories. X and Y support shifts and the last Z3 decision."""
from bridge840 import F,R,q,alpha,root,Row,product,sys,json,verify
from highest import Fork,assignment,add_lower,SUBTREES,plane as original_plane
from ybridge840 import YProject,W
from zshared840 import ZJoint

target=F('.7328407100')
shift=[tuple(F(7100,7000)*F(h) for h in k) for k in [
    ('.000034110','.000014970','.000090250'),
    ('.000236140','.000089460','.000327100')]]+[(0,0,0)]*6
den=10**14
# For each block the three rows use a,b,c,g,Q,x,y in that order.
extra=[[[29861219779019, 26585708736374, -17533521380901, 12607193353598, -42468412882618, -17533521380901, 19573318890240], [3769183843004, -3769183593004, 24424049056917, -24197612722182, 0, 24424049056917, -24197612722182], [70871158461469, 56498616669141, 0, 12259076223028, -100000000000000, 0, 0]], [[233720594125892, 199422706587012, -145701947104599, -134676451797762, -99044142078130, -145701947104599, 144537476004410], [22535164018712, -22535163768712, 146026302994162, -144672487304232, 0, 146026302994162, -144672487304232], [257695088753175, 178234475772137, 0, -279740014133961, -100000000000000, 0, 0]], [[7894120102048, 7028204957022, -4635166325835, 3332840952277, -11226960804325, -4635166325835, 5174407732134], [1792208280108, -1792208030108, 11613384110235, -11505715962105, 0, 11613384110235, -11505715962105], [52033211140658, 42428256353810, 0, 43407904758951, -100000000000000, 0, 0]], [[55539384135611, 49447206332133, -32610890988364, 23448330725581, -78987714611192, -32610890988364, 36404744645612], [6132950163823, -6132949913823, 39741091369720, -39372650123670, 0, 39741091369720, -39372650123670], [93312617646932, 72923405412167, 0, -24521183003138, -100000000000000, 0, 0]], [[224922094778411, 191915364060275, -140216942701404, -129606506297398, -95315588231014, -140216942701404, 139096308552189], [21725230873083, -21725230623083, 140777992214504, -139472833823523, 0, 140777992214504, -139472833823523], [249679591323628, 172932640533781, 0, -267137435448522, -100000000000000, 0, 0]], [[183373660126553, 156464053778534, -114315554520188, -105665116863676, -77708543012877, -114315554520188, 113401928023178], [17911893233973, -17911892983973, 116067827991921, -114991758520808, 0, 116067827991921, -114991758520808], [211919116853941, 147891366242299, 0, -207704623845100, -100000000000000, 0, 0]]]
def plane(i,j):
    if i<2:return original_plane(i,j)
    return Row({k:F(x,den) for k,x in enumerate(extra[i-2][j]) if x})
r=F('0.00709956')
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
    if k>=2:m.ge(*(plane(i,2) for i in range(2,k)))
    if j==2:m.ge(*(plane(k,i)-shift[k][i]*a for i in [0,1]))
    m.ge(shift[k][j]*a-plane(k,j))
    return add_lower(m,SUBTREES[j])

def adjustment(a,b,c,d,Q):
    return 2*(F('1.40185')*a-Q)-F('.2')*(c-a)-F('.65')*(b-a)

def apply_cut(m,tag,end,plain=False):
    a,b,c,d,Q=[at(m,tag+k) for k in ('a','b','c',end,'Q')]
    both=[]
    for i,h in enumerate(shift):
        u=plane(i,2)
        line=(u[0]-h[2])*a+u[1]*b+u[3]*d-Q
        if not plain and i in (1,3,6):both.append(line)
        else:m.ge(line)
    if both:m.group(tag+'tilt',[both,[v+adjustment(a,b,c,d,Q) for v in both]])

def more(x,j,h,g,Q):
    B=j-x
    C=h-x
    z=F('1.40193')*x+F('.6')*B-Q-F('.021')*C
    return [F('.00190')*x-C,F('.0585')*x-g+x,z,z-F('2.72')*(g-F('1.057469')*x)]

def blocks(x,j,h,g,Q):
    D=g-x
    C=h-x
    B=j-x
    E=x+g-R/4*(x+j+h+g)
    gain=Q-2*(x-E)
    lines=[(plane(k,2)[0]-shift[k][2])*x+plane(k,2)[1]*j+plane(k,2)[3]*g-Q for k in range(8)]
    bare=lines[1]+shift[1][2]*x
    tilt=adjustment(x,j,h,g,Q)
    bound=F('.0020484')*x-F('.86642')*C-gain
    coarse=[bound+F('.515')*B,bound+F('.17')*B+F('.6')*(D-F('.0567978')*x),
            bound+F('.0000006')*x+F('1.4')*B-F('1.5')*(D-F('.0567978')*x)]
    return lines,bare,tilt,coarse,gain
def expand(m,tag,end):
    x,j,h,g,Q=[at(m,tag+i) for i in ('a','b','c',end,'Q')]
    old=F('1.0581')*x-g
    assert m.rows.count(old)==1
    m.rows[m.rows.index(old)]=F('1.0585')*x-g
    lines,bare,tilt,coarse,gain=blocks(x,j,h,g,Q)
    z=more(x,j,h,g,Q)
    z+= [gain-j+x,F('.002049')*x-gain]
    idx=m.tags.index(tag+'tilt')
    orig=m.groups[idx]
    assert orig==[[lines[i]for i in (1,3,6)],[lines[i]+tilt for i in (1,3,6)]]
    # Replace exactly the rows that are not shared with the added event.
    diff=[bare,lines[7],coarse[2]]
    for item in diff:
        while item in m.rows:m.rows.remove(item)
    loose=[lines[i]for i in (0,2,4,5)]+coarse[:2]
    for item in loose:
        if item not in m.rows:m.ge(item)
    m.groups[idx]=[o+diff for o in orig]+[z]
def broaden(m):
    for tag in list(m.tags):
        if tag.endswith('/tilt'):expand(m,tag[:-4],'d')
    return m

def legs(v,j,s,t):
    return [(r+F('.000029'))*v-(j-v)-F('2.34')*(s-j)-F('2.288')*(t-s),
            r*v-F('1.18')*(j-v)-F('2.18')*(s-j)-F('2.288')*(t-s)]
def ymodel(bent=False):
    m=YProject(W,limit=0 if bent else r)
    if bent:m.ge(*(-u for u in legs(*[at(m,n) for n in m.names[:4]])))
    for i in ('10','12','20','21'):
        apply_cut(m,i+'/','d')
        a,b,c,g=[at(m,i+'/'+k) for k in 'abcd']
        m.ge(a+g-at(m,'W4')-(1+target)/4*(a+b+c+g))
    return broaden(m)

from ycuts import System
from itertools import permutations,combinations
class ExtraY(System):
    def __init__(self,weights,limit=F('.007862'),detail=0):
        self.names,self.rows,self.groups,self.tags=[],[],[],[]
        x,y,z,w,t,n,v=self.vs("W1 W2 W3 W4 y1 y20 y22")
        self.ge(y-x,z-y,w-z,x-F('.96')*w)
        self.ge(weights[0]*(y-x)+weights[1]*(z-y)+weights[2]*(w-z)-limit*x)
        for name,lots in zip(('20','21','01','02'),[(z,x,y,v),(z,y,x,v),(x,y,z,n),(x,z,y,n)]):
            i,j,k,p=lots
            s,a,b,c,d,Q=self.vs('y3 a b c d Q',name+'/')
            H=(t+i,p+j,s+k)
            # D can have raised the highest of the first three.
            self.ge(b-a,c-b,F('1.0024')*a-c,d-F('1.055')*a,F('1.0581')*a-d,
                    a+d-w-(1+target)/4*(a+b+c+d))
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
            apply_cut(self,name+'/','d')
W=(1,F('2.18'),F('2.288'))
V=(1,2,2)

class Capacities(ExtraY):
    def __init__(self,mu,coeff=None):
        super().__init__(W,limit=F(0),detail=1)
        V,J,S,T=map(lambda i:Row({i:1}),range(4))
        self.ge(r*V-(J-V)-W[1]*(S-J)-W[2]*(T-S))
        self.val=K=self.v('common')
        if coeff is not None:
            c1,c2,c3,c4=map(F,coeff)
            self.ge(K-c1*V-c2*(J-V)-c3*(S-J)-c4*(T-S))
        for i in ('20','21','01','02'):
            v=lambda nm:Row({self.names.index(nm):1})
            x,y,z=v('y1'),v('y2'+i[0]),v(i+'/y3')
            a,b,c,g,Q=map(lambda nm:v(i+'/'+nm),['a','b','c','d','Q'])
            C,Y=self.vs('C Y',i+'/')
            self.ge((3-target)*C-b-c-T,a+g-T-(1+target)*C,Q-a-b+J+S,Y-a+S)
            self.ge(*(t-Y for t in (x,y,z)),*(t+u-Q for t,u in combinations((x,y,z),2)))
            self.group(i+'/min',[[Y-t] for t in (x,y,z)])
            self.ge(Q-2*Y)
            self.ge(mu*(a-target*C)+C-Y-K)

kinds=(0,1,0,0)
caps=[tuple(map(F,x)) for x in [
    ('1.04998698','.943','.491','-.5934714'),
    ('1.90874574','1.649','1.0149686','-.1141974'),
    ('1.05309125','.6038','-.89','-1.79'),
    ('1.05080629','.69126','.222','-1.059')]]
def value(coeff,w):
    a,b,c,d=coeff
    v,j,s,t=w
    return a*v+b*(j-v)+c*(s-j)+d*(t-s)
from ycuts import total
fixed=('W1','W2','W3','W4','x','z','U')
class Twin(Capacities):
    def __init__(self):
        # Put observable coordinates first. The old common score is x+U.
        orig=Capacities(0)
        self.names,self.rows,self.groups,self.tags=[],[],[],[]
        for k in fixed:self.v(k)
        v,x,z,u=[at(self,k) for k in ('W1','x','z','U')]
        self.ge(z-x,x-F('.80')*v,F('.92')*v-z,u-F('.116')*v,F('.39')*v-u)
        def var(k):
            if k=='common':return x+u
            if k in fixed:return at(self,k)
            return self.v(k)
        vs=[var(k) for k in orig.names]
        def conv(h):return total(w*vs[i] for i,w in h.items())
        self.ge(*(conv(h) for h in orig.rows))
        for tag,choices in zip(orig.tags,orig.groups,strict=True):
            self.group(tag,[[conv(h) for h in branch] for branch in choices])
        for j in ('20/','21/','01/','02/'):
            a,b,c,g,Q,C,Y=[at(self,j+k) for k in ('a','b','c','d','Q','C','Y')]
            N=2*q*a-(2-R/2)*(g-a)+R/2*(b+c-2*a)
            self.ge(Q-N-b+a,N+F('.002049')*a-Q)
            A,B=a-target*C,C-Y-u
            self.ge(A-x,A+B-x-z)
            self.group(j+'distinct',[[A-z],[B-z]])

def projection(model,tree,stats=None):
    # Verify the whole branching pattern. Each leaf yields one necessary
    # inequality in the observed coordinates, conditional on that leaf.
    rows,groups=model.enumerate_rows()
    n=len(model.names)
    assert n==len(set(model.names)) and all(groups)
    for h in rows:
        assert all(type(i)==int and 0<=i<n and type(c) in (F,int) for i,c in h.items())
    out=set()
    def visit(t,allowed,todo):
        tag,items=t
        if tag=='cut':
            assert items
            for i,w in items:assert type(i)==int and i in allowed and type(w)==int and w>0
            co=total(w*rows[i] for i,w in items)
            u=[F(co.get(i,0)) for i in range(7)]
            u[0]+=sum(100*max(v,0) for i,v in co.items() if i>=7)
            d=max(map(abs,u))
            assert d>0
            out.add(tuple(k/d for k in u))
            if stats is not None:stats[0]+=1
        else:
            assert type(tag)==int and tag in todo
            for child,part in zip(items,groups[tag],strict=True):
                visit(child,allowed.union(part),todo-{tag})
    visit(tree,set(range(len(model.rows))),set(range(len(groups))))
    assert out
    return [Row((i,z) for i,z in enumerate(c) if z) for c in sorted(out)]

def extend(m,at,Row):
    m.v('y21')
    names=m.names.copy()
    for old,new in [('20/','10/'),('21/','12/')]:
        for key in names:
            if key.startswith(old):m.v(key.replace(old,new))
        idxs={i for i,k in enumerate(names) if k.startswith(old)}
        def conv(row):
            out=Row()
            for i,t in row.items():
                key=names[i]
                key={'W2':'W3','W3':'W2','y22':'y21'}.get(key,key.replace(old,new))
                out=out+t*at(m,key)
            return out
        for row in list(m.rows):
            if idxs.intersection(row):
                y=conv(row)
                diff=at(m,new+'Y')-at(m,new+'a')
                if y==diff+at(m,'W2'):y=diff+at(m,'W3')
                m.ge(y)
        for tag,grp in list(zip(m.tags,m.groups)):
            if any(idxs.intersection(row) for alt in grp for row in alt):
                m.group(tag.replace(old,new),[[conv(r) for r in alt]for alt in grp])
    return m

def capmodel(i):
    sy=Capacities(kinds[i],caps[i])
    return broaden(extend(sy,at,Row))

def models():
    yield 'Y',ymodel()
    yield 'Y2',ymodel(True)
    for i,coeff in enumerate(caps):yield 'C'+str(i),capmodel(i)
    for k,j in product(range(len(shift)),range(3)):
        for sel in product((0,1),repeat=3):
            tag=''.join(map(str,sel))
            yield f'{tag}/{k}/{j}',xmodel(k,j,sel)
