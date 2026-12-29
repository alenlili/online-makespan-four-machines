"""First answer of rank 1 in the selected interval and rank 2 outside it."""
import paths8407100 as a
from paths8407100 import at,p,F
from zshared840 import init,relaxpack,zmass
from ycuts import System
from itertools import combinations
sides=('00/','01/','20/','21/')
floor=F('.000005')
fence=F('.00004')
roof=F('.00128')
def switch(v,x):
    m,b,c,d=v
    H=c+x
    return (0<F('.135')*H<=m<=F('.145')*H and d<=F('.17')*H and floor*m<=c-b<=roof*m)
class Branch(System):
    def __init__(self,mask=()):
        init(self)
        subset=sides
        H,m,b,c,g,Q,y=self.vs('H aU bU cU gU QU y')
        rest=[m,b,c,g]
        Z1=H-rest.pop(1)
        self.ge(b-m,c-b,g-c,F('.1915')*H-g)
        self.ge(F("1.11")*m-g,m-F(".1")*H)
        for j in range(3):
            low=rest.copy()
            e=low.pop(j)
            J=e+y
            self.ge(p.gamma*H-J,p.gamma*J-H)
            self.group('width',[[A*L-C*(d-L)-(low[1]-low[0]) for L,d in ((H,J),(J,H))] for A,C in p.curves])
            if not any(str(j)+str(i)+'/' in subset for i in (0,1)):continue
            u,w,z=self.vs('E F z',str(j)+'/')
            A,B=H+u,J+w
            self.ge(p.gamma*H-A,p.gamma*H-B)
            self.group('AH',[[H-J,-w],[J-H,-u]])
            for k in (0,1):
                t=str(j)+str(k)+'/'
                if t not in subset:continue
                x4=self.v(t+'x4')
                Z=[Z1,y,z,x4]
                hh=[A,B,z+low[k],x4+low[1-k]]
                W=self.vs('V J S W',t)
                v,jj,s,T=W
                (a.lowterms if t in mask else a.zs.y_terms)(self,W,H,t)
                self.ge(H-v,J-v)
                zmass(self,Z,hh,W)
                self.ge(*(i+r-v-jj for i,r in combinations(hh,2)))
                self.ge(p.r*v-(jj-v)-p.p0*(s-jj)-p.W[2]*(T-s))
                if t not in mask:
                    p.apply_cut(self,t,'g')
                    self.group('two bounds',[[h] for h in p.legs(v,jj,s,T)])
                a1,b1,c1,g1,K=[at(self,t+n) for n in ('a','b','c','g','C')]
                self.ge(a1+g1-T-(1+p.target)/4*(a1+b1+c1+g1),
                      (3-p.target)*K-b1-c1-T,a1+g1-T-(1+p.target)*K)
                AA=a1-p.target*K
                L=K-a1+s
                relaxpack(self,Z,Q,(AA,L),t,1)
                X=at(self,t+'z0');pair=at(self,t+'z01')
                self.ge(X-v+g,pair-2*v+g+c,pair-2*X)
                self.group('lowerpair',[[pair-Z1-y],[pair-v-jj+g+c]])
                mark=x4 if k==0 else z
                if j==2:mark=y
                self.group('lowermark',[[X-v+c],[X-mark]])
                if t in mask:continue
                for mu,coeff in zip(p.kinds,p.caps,strict=True):
                    self.ge(p.value(coeff,(v,jj,s,T))-Q-(pair if mu else X))
                self.group(t+'cm',[[F('.0004')*v-jj+v],[jj-v-F('.00135')*v],[a.area_bound*v-X-Q-F('.14073')*(jj-v)-F('1.0181')*(s-jj)-F('1.4')*(T-s)]])

def rank_model(mask=(),mode=""):
    z=Branch(mask)
    H,m,b,c,g,Q,y=[at(z,n)for n in z.names[:7]]
    E=m+g-(1+p.target)/4*(m+b+c+g)
    z.group('pairU',[[Q-m-b+2*E],[Q-F('1.5')*m],[Q-(1+F(68,93)/p.alpha)*m+E]])
    a.deny_low(a.minimal(z))
    if mode.startswith('near_'):x0,x1=floor,fence
    elif mode:x0,x1=fence,roof
    else:x0,x1=floor,roof
    z.ge(c-b-x0*m,x1*m-c+b)
    mode=mode.removeprefix('near_')
    if mode=="high":z.ge(g-F('1.054')*m)
    if mode=="low":z.ge(F('1.054')*m-g)
    return a.complete(z,sides,mask) if mask else z

def outside():
    z=a.front()
    H,m,b,c,g,Q,y=[at(z,n)for n in z.names[:7]]
    z.group('outside',[[F('.135')*H-m],[m-F('.145')*H],[g-F('.17')*H],[floor*m-c+b],[c-b-roof*m]])
    return z

def subset(i):
    return {v for j,v in enumerate(sides) if i&(1<<j)}

def reconstruct(z,trees,stats=None):
    m=a.six()
    out=[]
    for tag,tree in trees:
        assert tag in sides
        cuts=p.projection(m,tree,stats)
        a.apply_proof(z,tag,a.core(cuts,10**12))
        out.append((m,tree,cuts))
    return z,out

def file(key):
    import json
    from pathlib import Path
    return json.loads(Path(__file__).with_name(key+'.json').read_bytes())

def joint(mode,stats=None):
    d=file('joint_'+mode)
    z=outside() if mode=='outside' else rank_model(mode=mode)
    for tag in (a.tags if mode=='outside' else sides):
        v,j,s,t,x,y,h,Q=[p.at(z,tag+i)for i in ('V','J','S','W','a','b','c','Q')]
        f=s-v
        z.ge(2*(h-x)-f,2*(Q-2*x+j+s)-j+v)
        z.group(tag+'first pair',[[2*(Q-2*x+j+s)-f],[Q-x-y+v+s]])
    a.complete(z,a.tags if mode=='outside' else sides)
    z,opts=reconstruct(z,d['trees'],stats)
    return z,opts,d['proof'],d['seeds']

def all_inputs():
    opts=[];seeds=[];pairs={}
    for mode in ('outside','low','high','near_low','near_high'):
        z,o,pr,points=joint(mode)
        opts.extend(o);seeds.extend(points)
        pairs[mode]=(z,pr)
    return opts,seeds,pairs
