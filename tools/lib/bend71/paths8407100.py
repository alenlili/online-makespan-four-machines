"""Additional Y paths, compression on the observation domain and joint Z proof."""
import json
from pathlib import Path
import proof8407100 as p
from proof8407100 import F,at
from ycuts import Row,total

def six():
 m=p.Twin()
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
          newer=conv(row)
          # In the Q >= a+b-J-S and C capacity rows the swap J,S leaves J+S unchanged.
          # Y >=a-S is sharpened only if all origins are <=J; here restore S.
          Y=at(m,new+'Y');a=at(m,new+'a')
          if newer==Y-a+at(m,'W2'):newer=Y-a+at(m,'W3')
          m.ge(newer)
    for tag,grp in list(zip(m.tags,m.groups)):
       if any(idxs.intersection(row) for alt in grp for row in alt):
          m.group(tag.replace(old,new),[[conv(r) for r in alt]for alt in grp])
 return p.broaden(m)

def joint(jlist=(1,2),caps=True,mask=()):
 z=p.ZJoint(jlist,strict=2,maxgap=p.spread())
 H,a,b,c,g,U,y=[at(z,k) for k in z.names[:7]]
 for j in range(3):
    vals=[a,b,g]
    J=vals.pop(j)+y
    z.ge(p.gamma*H-J,p.gamma*J-H)
    z.group('width',[[A*L-C*(d-L)-(vals[1]-vals[0]) for L,d in ((H,J),(J,H))] for A,C in p.curves])
 for j in jlist:
    for k in (0,1):
        tag=str(j)+str(k)+'/'
        v,jj,s,t=[at(z,tag+x) for x in ('V','J','S','W')]
        z.ge(p.r*v-(jj-v)-p.p0*(s-jj)-p.W[2]*(t-s))
        p.apply_cut(z,tag,'g',tag in mask)
        z.group('two bounds',[[h] for h in p.legs(v,jj,s,t)])
        X=at(z,tag+'z0');pair=at(z,tag+'z01')
        z.ge(X-v+g,pair-2*v+g+c,pair-2*X)
        z.group('lowerpair',[[pair-H+c-y],[pair-v-jj+g+c]])
        mark=at(z,tag+'x4') if k==0 else at(z,str(j)+'/z')
        if j==2:mark=y
        z.group('lowermark',[[X-v+c],[X-mark]])
        a1,b1,c1,g1,K=[at(z,tag+n) for n in ('a','b','c','g','C')]
        z.ge(a1+g1-t-(1+p.target)/4*(a1+b1+c1+g1),
             (3-p.target)*K-b1-c1-t,a1+g1-t-(1+p.target)*K)
        A=a1-p.target*K
        L=K-a1+s-U
        z.ge(A-X,A+L-pair)
        z.group('strong F0',[[A+X-pair],[L+X-pair]])
        if caps:
           for mu,coeff in zip(p.kinds,p.caps,strict=True):
              z.ge(p.value(coeff,(v,jj,s,t))-U-(pair if mu else X))
 ix={i for i,name in enumerate(z.names) if name.startswith("21/")}
 z.rows=[row for row in z.rows if not ix.intersection(row)]
 gs=[(tag,grp) for tag,grp in zip(z.tags,z.groups) if not any(ix.intersection(row) for part in grp for row in part)]
 z.tags=[x[0]for x in gs];z.groups=[x[1]for x in gs]
 return z

def shared(z,tag):
 x=at(z,tag+'z0');y=at(z,tag+'z01')-x
 return [at(z,tag+k)for k in ('V','J','S','W')]+[x,y,at(z,'QU')]

def apply_proof(z,tag,rows):
 coords=shared(z,tag)
 z.group('support/'+tag,[[total(c*coords[i]for i,c in r.items())]for r in rows])

def support(row):
    # V=1, A+2.18B+2.288C<=r, .80<=x<=z<=.92, .116<=U<=.39.
    u,v,s,g,x,z,Q=[row.get(i,0)for i in range(7)]
    return (u+v+s+g+p.r*max(v+s+g,(s+g)/p.W[1],g/p.W[2],0)
            +max(F('.80')*(x+z),F('.92')*(x+z),F('.80')*x+F('.92')*z)
            +max(F('.116')*Q,F('.39')*Q))

def core(rows,scale=10**9):
    out=[]
    for row in rows:
        a=-row.get(6,0)
        factor=F(1,a) if a>F('.01') else F(1)
        nxt=Row({k:F(-(-v*factor*scale//1),scale)for k,v in row.items()})
        assert all(nxt.get(i,0)>=factor*row.get(i,0) for i in range(7))
        if support(nxt)<0 or any(support(nxt-r)<=0 for r in out):continue
        out=[r for r in out if support(r-nxt)>0]+[nxt]
    if not out:raise ValueError('all terms excluded')
    return out

def minimal(z):
 H,a,b,c,g,Q,y=[at(z,k)for k in z.names[:7]]
 B=b-a;C=c-a;D=g-a
 E=a+g-p.R/4*(a+b+c+g)
 N=2*(a-E)
 gain=Q-N
 V=F('.0020484')*a-F('.86642')*C
 F0=D-F('.0567978')*a
 excepts=[Q-F("1.5")*a,Q-(1+F(68,93)/p.alpha)*a+E]
 rows=[V+F('.515')*B-gain,V+F('.17')*B+F('.6')*F0-gain,V+F('.0000006')*a+F('1.4')*B-F('1.5')*F0-gain]
 for i in range(len(p.shift)):
    u=p.plane(i,2)
    rows.append((u[0]-p.shift[i][2])*a+u[1]*b+u[3]*g-Q)
 inc=p.adjustment(a,b,c,g,Q)
 # The three corrected inequalities have the same increment.
 plain=p.plane(1,2)
 bare=plain[0]*a+plain[1]*b+plain[3]*g-Q
 z.group('earliest',[[x]for x in excepts]+[[-r,-r-inc] if j in (4,6,9) else [-r] for j,r in enumerate(rows)]+[[-bare]])
 return z
def cap():
    m=six()
    v,j,s,t,x,z,U=[at(m,k)for k in m.names[:7]]
    A=j-v;B=s-j;C=t-s
    m.ge(A-F('.0004')*v,F('.00135')*v-A,x+U+F('.14073')*A+F('1.0181')*B+F('1.4')*C-F('1.05338831')*v)
    return m

folder=Path(__file__).parent

area_bound=F("1.05338831")
import zfront840 as zf,zshared840 as zs,check_z840 as cz
R=p.R
q=p.q
tags=('00/','01/','20/')
def local_rows(x,j,h,g,Q):
    D=g-x;C=h-x
    E=x+g-p.R/4*(x+j+h+g)
    delta=Q-2*(x-E)-j+x
    return E,delta,[D-F('.0514')*x,F('.05302')*x-D,F('.00080')*x-delta-C,E-F('.29625')*x]

def lowterms(m,w,unit,tag=''):
    V,J,S,G=w
    a,b,c,g,Q,K=m.vs('a b c g Q C',tag)
    E,delta,extra=local_rows(a,b,c,g,Q)
    m.ge(J-V,S-J,G-S,p.r*V-J+V-F('2.18')*(S-J)-F('2.288')*(G-S))
    m.ge(b-a,c-b,delta,*extra)
    m.ge(J+S-2*E+delta,2*(c-a)-S+V,2*(b-a+delta)-S+V,E-G,(4-R)*K-b-c-G,a+g-G-R*K)
    return a-q*K,K-a+S

def prelim():
    def coarse(m,w,unit,tag=''):
        V,J,S,T=w
        x,j,h,g,Q,K=m.vs("a b c g Q C",tag)
        E=x+g-p.R/4*(x+j+h+g)
        pair=Q-2*(x-E)
        m.ge(J-V,S-J,T-S,p.r*V-J+V-p.W[1]*(S-J)-p.W[2]*(T-S))
        m.ge(j-x,h-j,F('1.0024')*x-h,g-F('1.0514')*x,F('1.0585')*x-g)
        m.ge(E-F('.29625')*x,F('.3004')*x-E,pair-j+x,F('.002049')*x-pair)
        m.ge(Q-x-j+J+S,E-T,(3-p.target)*K-j-h-T,x+g-T-(1+p.target)*K)
        return x-p.target*K,K-x+S

    previous=cz.y_terms,zf.y_terms
    cz.y_terms=zf.y_terms=coarse
    try:
        for i,(key,m) in enumerate(cz.systems()):
            if i<3:continue
            if key.startswith("single/"):
                m.ge(p.spread()*at(m,'H')-at(m,'gU')+at(m,'mU'))
            if key in ('fit/1/1','fit/1/2'):
                a,b,c,d=map(lambda k:at(m,k),['aU','bU','cU','dU'])
                E=a+d-R/4*(a+b+c+d)
                assert m.tags[-1]=='fit'
                m.groups[-1]=[[m.Y[0]-x-y] for x in m.Z for y in (a-E,F(68,93)/p.alpha*a)]
            if key=='final/1/2':
                x,j,h,g,Q=[p.at(m,n)for n in ('a','b','c','g','Q')]
                _,bare,_,coarse_rows,_=p.blocks(x,j,h,g,Q)
                m.group('three events',[[F('.05302')*x-g+x],[bare,*coarse_rows],p.more(x,j,h,g,Q)])
            yield key,m
    finally:
        cz.y_terms,zf.y_terms=previous

def deny_low(z):
    H,a,b,c,g,Q,y=[at(z,k)for k in z.names[:7]]
    E,delta,extra=local_rows(a,b,c,g,Q)
    z.group('skip',[[Q-F('1.5')*a],[Q-(1+F(68,93)/p.alpha)*a+E]]+[[-row]for row in extra])
    return z


def complete(z,tags,mask=()):
    H,x,j,h,g,Q,y=[at(z,n)for n in z.names[:7]]
    old=z.groups[z.tags.index('earliest')]
    z.group('denyH',old[:2]+[[-w]for w in p.more(x,j,h,g,Q)])
    for tag in tags:
        if tag not in mask:p.expand(z,tag,'g')
    if set(mask)=={'01/'}:
        for tag in tags:
            v,j,s,t,x,y,h,Q=[p.at(z,tag+i)for i in ('V','J','S','W','a','b','c','Q')]
            f=s-v
            z.ge(2*(h-x)-f,2*(Q-2*x+j+s)-j+v)
            z.group(tag+'first pair',[[2*(Q-2*x+j+s)-f],[Q-x-y+v+s]])
    return z

def front(mask=()):
    original=zs.y_terms
    zs.y_terms=lambda m,w,H,tag: (lowterms if tag in mask else original)(m,w,H,tag)
    try:z=joint((0,2),caps=False,mask=mask)
    finally:zs.y_terms=original
    for tag in tags:
        v,j,s,t,x,x2,U=shared(z,tag)
        A=j-v;B=s-j;C=t-s
        if tag in mask:
            a,b,g,Q=[at(z,tag+k) for k in ('a','b','g','Q')]
            for k,h in enumerate(p.shift):
                u=p.plane(k,2)
                z.rows.remove((u[0]-h[2])*a+u[1]*b+u[3]*g-Q)
            i=z.groups.index([[k]for k in p.legs(v,j,s,t)])
            assert z.tags.pop(i)=='two bounds'
            z.groups.pop(i)
            continue
        for mu,coeff in zip(p.kinds,p.caps,strict=True):
            z.ge(p.value(coeff,(v,j,s,t))-U-(x+x2 if mu else x))
        z.group(tag+'cm',[[F('.0004')*v-A],[A-F('.00135')*v],[area_bound*v-x-U-F('.14073')*A-F('1.0181')*B-F('1.4')*C]])
    deny_low(minimal(z))
    _,a,b,c,g,Q,_=map(lambda k:at(z,k),z.names[:7])
    E=a+g-(1+p.target)/4*(a+b+c+g)
    blk=z.groups[z.tags.index('pairU')]
    blk[0]=[Q-a-b+2*E]
    blk[2]=[Q-(1+F(68,93)/p.alpha)*a+E]
    return complete(z,tags,mask) if mask else z

def masks():
    for i in range(1,8):
        yield {t for j,t in enumerate(tags) if i & (1<<j)}
