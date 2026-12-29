"""Exact joint X models, adapted from the separate structural analysis."""
from itertools import product
from ycuts import System,Row,total,F
from rules import R,q,alpha

def terms(a,b,c,d):
    N=2*q*a-(2-R/2)*(d-a)+(R/2)*(b+c-2*a)
    shift=d-F('1.056798')*a
    return N+F('.002049')*a,(-F('.2')*(c-a),F('.6')*shift,-F('.1')*shift)

ROUTES=("2103","2130","2301","2310")
PLANES=[(".25","0",".0000003"),("-.24","1.256",".0000002"),(".917","-1.663",".0000002")]


class Fork(System):
    def __init__(self,ratio=R,paths=ROUTES,
                 exact=True,post=True,insert=None,domain=True,gate=True):
        self.names,self.rows,self.tags,self.groups=[],[],[],[]
        self.input=self.vs("a b c d Q")
        self.jump=2
        self.q=ratio-1
        self.exact=exact
        R=self.q+1
        a,b,c,d,Q=self.input
        self.N=2*self.q*a-(2-R/2)*(d-a)+(R/2)*(b+c-2*a)
        self.gain=Q-self.N
        if domain:
            self.ge(b-a,c-b,d-c,d-F("1.053")*a,F("1.078")*a-d,
                    F("1.0024")*a-c,self.gain-b+a,Q)
        pool={}
        for path in paths:
            assert sorted(path)==list("0123")
            X=[]
            for k in range(4):
                if path[:k] not in pool:
                    pool[path[:k]]=self.v("x"+path[:k])
                X.append(pool[path[:k]])
            H=[self.input[int(i)]+x for i,x in zip(path,X)]
            if insert is not None:
                insert(self,path,X,H)
            self.add_terminal(path+"/",X,H,alpha,plain=insert is None)
        if domain and gate:
            self.ge(pool['']-F("3.17")*d)
        if post:
            E=d-F('1.0567978')*a
            B=b-a
            C=c-a
            V=F('.0020484')*a-F('.86642')*C
            self.ge(V+F('.515')*B-self.gain,V+F('.17')*B+F('.6')*E-self.gain,
                    V+F('.0000006')*a+F('1.4')*B-F('1.5')*E-self.gain)

SUBTREES=[
    ("2103","2130"),("2301","2310"),("2013","2031")
]
PLANES=[
    [
        ".298459624262356 .265724491731249 -.175242604020994 .126007908001214 -.424467532263569 -.175242604020994 .195637816259383",
        ".037682095584134 -.037682095584134 .244168279475606 -.241901326945848 0 .244168279475606 -.241901326945848",
        ".708693242148295 .564989124568961 0 .122692320369950 -1 0 0"
    ],
    [
        "2.336341733711995 1.993511519920791 -1.456460557705964 -1.346268877544716 -.990072856167280 -1.456460557705964 1.444873072469984",
        ".225293043365260 -.225293043365260 1.459828969795424 -1.446275354300414 0 1.459828969795424 -1.446275354300414",
        "2.576583186074216 1.782207109508830 0 -2.796605720965708 -1 0 0"
    ]
]


def plane(k,j):
    v=Row({i:F(s) for i,s in enumerate(PLANES[k][j].split()) if F(s)})
    v[0]+=F(2 if j<2 else 6,10**8)
    return v

def extra(m,path,X,H):
    name="extra"+path[:2]
    if name in m.names:
        e=Row({m.names.index(name):1})
    else:
        e=m.v(name)
    i=1 if path[1]=='3' else 0
    H[i]=H[i]+e
    j=2 if path[2]=='3' or path=='2310' else i
    H[j]=H[j]+m.v("extra"+path)


def limits(m,major=False):
    a=m.input[0]
    for i,name in enumerate(m.names):
        if name.startswith("extra"):
            m.ge(F(".1")*a-Row({i:1}))
        if major and name.startswith("x"):
            m.ge(Row({i:1})-F("3.3")*a,F("4.2")*a-Row({i:1}))


def initial(k,assign=extra,bounded=True):
    m=Fork(paths=SUBTREES[2],insert=assign,post=False,domain=False)
    a,b,c,d,Q=m.input
    assert m.names[:7]==["a","b","c","d","Q","x","x2"]
    x1=Row({5:1})
    x2=Row({6:1})
    m.ge(b-a,c-b,d-c,d-alpha*a,F("1.225")*a-d,m.gain-(b-a),Q)
    m.ge(alpha*(x1+c)-x2-d)
    if bounded:
        limits(m,major=True)
    base,planes=terms(a,b,c,d)
    if k<3:
        m.ge(Q-base-planes[k])
    else:
        m.ge(*(base+t-Q for t in planes))
        m.ge(d-F("1.053")*a,F("1.078")*a-d)
        if k>3:
            m.ge(F("1.0024")*a-c)
        E=d-F("1.0567978")*a
        B=b-a
        C=c-a
        V=F(".0020484")*a-F(".86642")*C
        m.ge(m.gain-V-[F(".68")*B,F(".515")*B,F(".17")*B+F(".6")*E,
                       F(".0000006")*a+F("1.4")*B-F("1.5")*E][k-3])
    return m

def assignment(sel):
    def give(m,path,X,H):
        tag='extra'+path[:2]
        i=sel[0]
        if tag in m.names:
            e=Row({m.names.index(tag):1})
        else:
            e=m.v(tag)
            m.ge(H[i]-H[1-i])
        H[i]=H[i]+e
        third_chosen=sel[1 if path[2]<path[3] else 2]
        highest=2 if third_chosen else i
        m.ge((H[2]-H[i]) if third_chosen else (H[i]-H[2]))
        H[highest]=H[highest]+m.v('extra'+path)
    return give


def add_lower(m,pair):
    for path in pair:
        v=Row({m.names.index(path+'/v'):1})
        x=Row({m.names.index(path+'/x'):1})
        m.ge(x-v+m.input[3])
    return m


def common(k,j,sel):
    m=Fork(paths=SUBTREES[j],insert=assignment(sel),gate=False)
    if j==2:
        m.ge(plane(k,0),plane(k,1))
    m.ge(-plane(k,j))
    return add_lower(m,SUBTREES[j])

def models():
    for sel in product(range(2),repeat=3):
        tag=''.join(map(str,sel))
        for k in range(7):
            yield tag+"/base/"+str(k),add_lower(initial(k,assignment(sel),False),SUBTREES[2])
        for k in range(2):
            for j in range(3):
                yield tag+f"/{k}/{j}",common(k,j,sel)


def cuts(system, proof):
    rows,groups = system.enumerate_rows()
    def visit(node, base, todo):
        label, members = node
        if label=="cut":
            assert members
            for i,w in members:
                assert type(w) is int and w>0 and type(i) is int and i in base
            row = total(w*rows[i] for i,w in members)
            line = [row.get(i,0) for i in range(5)]
            line[0] += 100*sum(v for i,v in row.items() if i>=5 and v>0)
            yield line
        else:
            assert type(label) is int and label in todo
            for extra,child in zip(groups[label],members,strict=True):
                yield from visit(child,base.union(extra),todo-{label})
    yield from visit(proof,set(range(len(system.rows))),set(range(len(groups))))

def verify(key,sy,proof):
    margins=[-l[0]-100*sum(max(0,v) for v in l[1:]) for l in cuts(sy,proof)]
    if not margins or min(margins)<=0:
        raise ValueError("no contradiction for "+key)
    return len(margins),min(margins)
