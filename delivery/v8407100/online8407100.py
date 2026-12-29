from pathlib import Path
import sys
project=Path(__file__).resolve().parents[2]
sys.path[:0]=[str(project/'tools/src'),str(project/'tools/lib/bend71'),str(project/'delivery/v8415')]
import joint_table71 as table
import coupled_decision71 as coupled
from split71 import choose as decide

"""Four online identical machines, target 1.73284071. Exact online decisions."""
from separate840 import (F,R,q,alpha,trigger as old_trigger,special_third as old_third,ordinary_third,
                         ysecond as gamma_second,root,restrict,file as base_file,plane,SUBTREES)
from terminal842 import Forecast
import rules
from proof8407100 import plane,xmodel,ymodel,shift,target,r,gamma,curves,spread,p0,Capacities,capmodel,caps,value,kinds,legs,Twin,projection

from functools import lru_cache
import json
@lru_cache(None)
def file(name):
    if name=='shift8407100':return data()[0]
    return base_file(name)

bound=1+target

def trigger(values,Q,x,y):
    i,info=old_trigger(values,Q,x,y)
    if info[1] is not None:return i,info
    pt=[*values,Q,x,y]
    for k in range(len(shift)):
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
    proof=file('shift8407100')[f'{tag}/{k}/{j}']
    left,right=SUBTREES[j]
    seen=dict(zip(m.names[:7],(*values,Q,x,y),strict=True))
    seen['x'+left[:2]]=z
    seen['extra'+left[:2]]=inc
    return restrict(m,proof,seen,lambda n:int(n=='x'+right[:3] or right in n))[0]

from dataclasses import dataclass
from paths8407100 import cap,front,masks
import rank8407100 as rk

@lru_cache(None)
def data():
    doc=rk.file('prefix8407100')
    return doc,cap()

@dataclass
class Plan:
    model:object
    seen:dict
    rank:int
    proof:object

def select_y(m,tree,obs,length):
    seen=dict(zip(m.names[:8],[*obs,length],strict=True))
    return choose_six(m,tree,seen)

def choose_six(m,tree,seen):
    major,sub=restrict(m,tree,seen,lambda n:int(n.startswith("2") or n=="y22"))
    if major:
        rank=2
    elif sub is None:
        rank=0
    else:
        rank,sub=restrict(m,sub,seen,lambda n:int(n.startswith("1") or n=="y21"))
    return rank,Plan(m,seen,rank,sub)

def area_test(obs):
    v,j,s,t,x,_,u=obs
    A=j-v
    return (F(".0004")*v<=A<=F(".00135")*v and
            x+u+F(".14073")*A+F("1.0181")*(s-j)+F("1.4")*(t-s)>=F("1.05338831")*v)

def projected(values,length,prior):
    doc,area=data()
    obs=[*values,prior[3],prior[2],prior[6]+prior[7]]
    if area_test(obs):return select_y(area,doc["area"],obs,length)
    v,j,s,t,x,z,w=obs
    if v>0 and F('.8')*v<=x<=z<=F('.92')*v and F('.116')*v<=w<=F('.39')*v:
        return coupled.first(obs,length)
    return 1,Farther(v,s,j+length)

def standard_first(values,p,big):
    v,j,s,t=values
    valid=j-v+p0*(s-j)+F('2.288')*(t-s)<r*v
    if valid and max(legs(v,j,s,t))>0:
        old=big+[0]*8
        for index,terms in enumerate(caps):
            mu=kinds[index]
            score=old[3]+mu*old[2]+old[6]+old[7]
            if score>=value(terms,values):
                m=capmodel(index)
                seen=dict(zip(m.names[:5],(*values,p),strict=True))
                seen['common']=score
                return choose_six(m,file('shift8407100')['C'+str(index)],seen)
        return projected(values,p,old)

    m=ymodel(valid)
    seen=dict(zip(m.names[:5],(*values,p),strict=True))
    rank,sub=restrict(m,file('shift8407100')['Y2' if valid else 'Y'],seen,lambda n:int(n.startswith('2') or n=='y22'))
    return rank+1,(m,seen,rank,sub)

def standard_second(info,p):
    if info is None:return 0
    m,seen,rank,sub=info
    return gamma_second(info,p)

def regular_second(info,length):
    if not isinstance(info,Plan):return standard_second(info,length)
    if info.proof is None:return 0
    known=dict(info.seen)
    for j in range(3):
        known["y2"+str(j)]=length if info.rank==j else 0
    return restrict(info.model,info.proof,known,lambda n:int(n[:2] in ("02","12","21")))[0]

def width(x,y):
    return max(A*min(x,y)-C*abs(x-y) for A,C in curves)
def possible(H,low,y,j):
    a,b,g=low
    J=y+low[j]
    return max(H,J)<gamma*min(H,J) and (g-b,g-a,b-a)[j]<width(H,J)
def passes(t):
    lo,mid,hi=sorted(t)
    return mid-lo+p0*(hi-mid)<r*lo

@lru_cache(None)
def competing(mode):
    mixed=rk.file("mixed8407100")
    return [table.decision(mode)]+[(front(mask),mixed['m'+str(i)]) for i,mask in enumerate(masks(),1)]

@lru_cache(None)
def extra_mixed():
    f=rk.file('mixed18407100')
    return [(rk.rank_model(rk.subset(i)),f['j'+str(i)])for i in range(1,16)]

def switched_second(H,v,g,Q,y):
    m,b,c,d=v
    for j in range(3):
        if not possible(H,(m,c,g),y,j):return j,None
    mode=table.select(True,H,m,b,c,g,Q)
    models=[table.decision(mode)]+extra_mixed()
    chosen=[]
    for right in range(4):
        left_only=[]
        for left in range(4):
            z,tree=models[4*right+left]
            obs=dict(zip(z.names[:7],(H,m,b,c,g,Q,y),strict=True))
            side,sub=decide(z,tree,obs,lambda n:int(n.startswith('2')))
            if sub is None:return 0,()
            if side:
                chosen.append((z,obs,sub))
                break
            left_only.append((z,obs,sub))
        else:return 0,("both",0,left_only)
    return 2,("both",2,chosen)

def switched_third(info,H,J,inc,length):
    _,first,proofs=info
    for off in (0,1):
        for m,seen,t in proofs[off::2]:
            obs=dict(seen)
            tag=str(first)
            obs[tag+"/E"]=inc if H>=J else 0
            obs[tag+"/F"]=inc if J>H else 0
            obs[tag+"/z"]=length
            side,_=decide(m,t,obs,lambda n:int(n.startswith(tag+"1/")))
            if not side:break
        else:return 1
    return 0

class Farther:
    def __init__(self,v,s,H):
        self.v,self.s,self.H=v,s,H

def yfirst(values,length,big):
    v,j,s,t=values
    if t<F(".29755")*(j+length):
        return 1,Farther(v,s,j+length)
    return standard_first(values,length,big)

def ysecond(info,length):
    if isinstance(info,coupled.Window):return coupled.second(info,length)
    if isinstance(info,Farther):
        return int(info.v<info.s and info.v+info.s+2*length>2*info.H)
    return regular_second(info,length)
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
                move,note=yfirst(s,p,self.big)
                tag='Y1'
            elif self.stage and self.stage[0]=='shifted':
                _,j,v,Q,x=self.stage
                H=v[1]+x
                if (d==H and a==v[0] and b==v[2] and c>=v[3] and
                    c<=F('.1915')*H and F('.75')*H<p<=F('1.1')*H):
                    move,info=switched_second(H,v,c,Q,p)
                    tag='Z2'
                    stage=('Z2',H,s[move]+p,info)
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
            if tag=='J3' and rk.switch(s,p):
                move,tag=1,'JB'
                stage=('shifted',move,tuple(s),top[2]+top[3],p)
            else:stage=('first',move,tuple(s),top[2]+top[3],p)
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
        common=H,a,b,c,g,Q,y
        mode=table.select(False,H,a,b,c,g,Q)
        # For each possible event on 20, either exclude 20 or obtain
        # a subproof excluding side 0 for every event pair on 00 and 01.
        for off in (0,4):
            keep=[]
            for z,tree in competing(mode)[off:off+4]:
                seen=dict(zip(z.names[:7],common,strict=True))
                rank,sub=decide(z,tree,seen,lambda n:int(n.startswith("2")))
                if rank:break
                if sub is None:return 0,()
                keep.append((z,seen,sub))
            else:return 0,tuple(keep)
        return 2,()

    def zthird(self,H,J,info,a,b,c,d,length):
        if info is None:
            for i,low in enumerate((a,b)):
                if not passes((c,d,low+length)):return i
            return 0
        if not info:return 0
        inc=c+d-H-J
        if info[0]=='both':return switched_third(info,H,J,inc,length)
        for off in (0,1):
            for z,seen,sub in info[off::2]:
                known=dict(seen)
                known["0/E"]=inc if H>=J else 0
                known["0/F"]=inc if J>H else 0
                known["0/z"]=length
                side,_=decide(z,sub,known,lambda n:int(n.startswith("01/")))
                if not side:break
            else:return 1
        return 0

if __name__=="__main__":
    import sys
    alg=Scheduler()
    for line in sys.stdin:
        for token in line.split():
            i=alg.push(F(token))
            print(i,alg.branch,*alg.loads)
