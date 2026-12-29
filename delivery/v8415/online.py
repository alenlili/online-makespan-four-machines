"""Four online identical machines, target 1.7328415. Exact online decisions."""
from separate840 import (F,R,q,alpha,trigger as old_trigger,special_third as old_third,ordinary_third,
                         ysecond,root,restrict,file,plane,SUBTREES)
from terminal842 import Forecast
import rules
from proof8415 import xmodel,ymodel,zmodel,shift,target,r,gamma,curves,spread,p0

bound=1+target

def trigger(values,Q,x,y):
    i,info=old_trigger(values,Q,x,y)
    if info[1] is not None:return i,info
    pt=[*values,Q,x,y]
    for k in range(2):
        if plane(k,2).dot(pt)<=shift[k][2]*values[0]:
            j=next(j for j in range(3) if plane(k,j).dot(pt)<=shift[k][j]*values[0])
            return (1,2,0)[j],(j,('shift',k),tuple(values),Q,x,y)
    return i,info

def special_third(info,lo,hi,tall,inc,z):
    j,kind,values,Q,x,y=info
    if kind is None or kind[0]!='shift':return old_third(info,lo,hi,tall,inc,z)
    k=kind[1]
    H=x+values[2]
    J=y+values[(1,3,0)[j]]
    assert tall==max(H,J)+inc
    sel=(int(J>H),int(lo+z>tall),int(hi+z>tall))
    tag=''.join(map(str,sel))
    m=xmodel(k,j,sel)
    proof=file('shift8415')[f'{tag}/{k}/{j}']
    left,right=SUBTREES[j]
    seen=dict(zip(m.names[:7],(*values,Q,x,y),strict=True))
    seen['x'+left[:2]]=z
    seen['extra'+left[:2]]=inc
    return restrict(m,proof,seen,lambda n:int(n=='x'+right[:3] or right in n))[0]

def yfirst(values,p):
    m=ymodel()
    seen=dict(zip(m.names[:5],(*values,p),strict=True))
    rank,sub=restrict(m,file('shift8415')['Y'],seen,lambda n:int(n.startswith('2') or n=='y22'))
    return rank+1,(m,seen,rank,sub)

def width(x,y):
    return max(A*min(x,y)-C*abs(x-y) for A,C in curves)
def possible(H,low,y,j):
    a,b,g=low
    J=y+low[j]
    return max(H,J)<gamma*min(H,J) and (g-b,g-a,b-a)[j]<width(H,J)
def passes(t):
    lo,mid,hi=sorted(t)
    return mid-lo+p0*(hi-mid)<r*lo

class Scheduler:
    z_gate=True
    min_gate=F('.19')
    def __init__(self):
        self.loads=[0]*4;self.big=[]
        self.flags=[0]*4;self.last=[0]*4
        self.saved=[None]*4
        self.stage=None
        self.branch=None

    def push(self,p):
        if type(p) not in (int,F) or p<=0:raise ValueError('positive exact length expected')
        p=F(p)
        order=sorted(range(4),key=self.loads.__getitem__)
        s=[F(self.loads[i]) for i in order]
        a,b,c,d=s
        big=sorted(self.big+[p],reverse=True)[:12]
        marked=[self.flags[i] for i in order]
        hi=order[3]
        move,tag=rules.select(s,p,big,marked,self.last[hi],self.last[order[2]])
        if tag=='F0' and b+p<=bound*max(F(sum(s)+p,4),rules.opt4(big)):
            move,tag=1,'F'
        stage=None;note=None
        if self.stage and self.stage[0] in ('A2','Z2'):
            _,H,J,info=self.stage
            is_z=self.stage[0]=='Z2'
            if H<=alpha*c and d<=alpha*H and p<=(F('.28') if is_z else F('.15'))*H:
                move,tag=3,'AH'
                stage=self.stage
            elif H<=alpha*c and d<=alpha*H and F('.75')*H<p<=F('1.1')*H:
                if is_z:move,tag=self.zthird(H,J,info,a,b,c,d,p),'Z3'
                else:move,tag=special_third(info,a,b,d,c+d-H-J,p),'A3'
        if tag=='S':
            stage=self.stage if self.stage and self.stage[0] not in ('A2','Z2') else None
        elif tag not in ('F','F0','H','D','D2','AH','A3','Z3'):
            if marked[3] in (4,5) and 10*c<9*d and 100*p<=112*d:
                if 100*c<=34*d and 100*p>65*d and 10*p<=11*d:
                    memo=self.saved[hi]
                    if marked[3]==4:
                        f,j=memo
                        move,tag=f.second(j,p),'Nstar'
                    else:move,tag=ysecond(memo,p),'Y2'
                else:move,tag=0,'L'
            elif tag=='J2' and 0<d<=alpha*a and 2*d<p<=F('2.2')*d:
                f=Forecast(s,self.big,p,target)
                move,tag=f.first(),'Jstar'
                note=f,move
            elif tag=='J2' and 0<24*d<=25*a and F('2.23')*d<p<=F('2.5')*d:
                move,note=yfirst(s,p)
                tag='Y1'
            elif self.stage and self.stage[0]=='first':
                _,j,v,Q,x=self.stage
                H=v[j]+x
                if j==1 and d==H and 28*d<=100*b<=31*d and 100*c<=34*d and 675*d<1000*p<=1100*d:
                    ep=F('1.0024')
                    move=next((i for i in (0,1) if ep*(s[i]+p)<H or s[i]+p>ep*H),0)
                    tag='GY'
                elif (self.z_gate and j==2 and d==H and a==v[0] and b==v[1] and c>=v[3] and
                      c<=F('.1915')*H and F('.75')*H<p<=F('1.1')*H):
                    move,info=self.zsecond(H,v,c,Q,x,p)
                    tag='Z2'
                    stage=('Z2',H,s[move]+p,info)
                elif (j==2 and d==H and 0<a==v[0] and b==v[1] and c>=v[3] and
                      a>=self.min_gate*H and c<=F('.240')*H and c<=F('1.11')*a and
                      alpha*(a+p)>=H and c+p<=alpha*H):
                    move,info=trigger((a,b,v[2],c),Q,x,p)
                    tag='A2'
                    stage=('A2',H,s[move]+p,info)
                elif tag=='L' and d==H and a==v[0] and b==v[3-j] and c>=v[3]:
                    stage=('plain',j,v,Q,c,x,p)
            elif self.stage and self.stage[0]=='plain' and tag in ('M0','M3'):
                _,j,v,Q,g,x,y=self.stage
                H=v[j]+x
                if (v[0]>=self.min_gate*H>0 and a==v[3-j] and b>=g
                    and not (self.z_gate and j==2 and v[0]>=F('.215')*H)
                    and [c,d]==sorted([H,v[0]+y])):
                    move=ordinary_third(j,v,Q,g,b,x,y,p)
                    tag=('M0','M3')[move]
                else:move,tag=1,'M3'
        # A new initial move is recognized regardless of earlier records.
        if tag in ('J2','J3'):
            top=self.big+[0]*4
            stage=('first',move,tuple(s),top[2]+top[3],p)
        elif tag in ('M0','M3') and (self.stage is None or self.stage[0]!='plain'):
            move,tag=1,'M3'
        machine=order[move]
        self.stage=stage;self.branch=tag
        self.big=big
        self.loads[machine]+=p
        self.last[machine]=p
        if tag not in ('D2','AH'):
            self.flags[machine]={'K':3,'Jstar':4,'Y1':5}.get(tag,int(tag in ('N','M2','G','Nstar','Y2','GY','A2','Z2')))
            self.saved[machine]=note
        return machine



    def zsecond(self,H,v,g,Q,x,y):
        a,b,c,d=v
        for j in range(3):
            if not possible(H,(a,b,g),y,j):return j,None
        return 1,(H,a,b,c,g,Q,y)

    def zthird(self,H,J,info,a,b,c,d,p):
        if info is None:
            for j,u in enumerate((a,b)):
                if not passes((c,d,u+p)):return j
            return 0
        m=zmodel()
        seen=dict(zip(m.names[:7],info,strict=True))
        inc=c+d-H-J
        seen['1/E']=inc if H>=J else 0
        seen['1/F']=inc if J>H else 0
        seen['1/z']=p
        return restrict(m,file('shift8415')['Z'],seen,lambda n:int(n.startswith('11/')))[0]

if __name__=='__main__':
    import sys
    alg=Scheduler()
    for line in sys.stdin:
        for token in line.split():
            i=alg.push(F(token))
            print(i,alg.branch,*alg.loads,flush=True)
