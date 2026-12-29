"""Retain the exact joint branch choices from the 36-path witness and alter the H knee."""
from join36_70 import *
import middle70 as mid
from pathlib import Path
from fractions import Fraction
old=F('.057469')
def bend(k):
    normal=p.more
    def fn(a,b,c,g,Q):
        r=normal(a,b,c,g,Q)
        r[-1]=r[-1]+F('2.72')*(k-old)*a
        return r
    p.more=fn
def select(m,x):
    def val(r):return sum(w*x[i]for i,w in r.items())
    best=[]
    for i,b in enumerate(m.groups):
        valid=[(j,min(map(val,y)))for j,y in enumerate(b)if min(map(val,y))>=0]
        best.append(max(valid,key=lambda k:k[1])[0])
    return best
def moves(m,idx):
    n=m.tags.index('denyH')
    assert len(m.groups[n])==6
    assert idx[n]==4
    cols={k:mid.p.at(m,k)for k in m.names}
    shift={}
    for i,name in enumerate(m.tags):
        if name=='denyH':
            for j in [4,5]:
                for q in m.groups[i][j]:
                    if j==5:shift[id(q)]=-F('2.72')*cols['aU']
        if name.endswith('/tilt'):
            w=name[:-4]
            h=cols[w+('d'if 'live/'in name else 'g')]
            a=cols[w+'a']
            group=m.groups[i][2]
            assert group[3]==group[2]-F('2.72')*(h-F('1.057469')*a)
            shift[id(group[3])]=F('2.72')*a
    return n,shift
def subproblem(m,idx,n,shift,arm):
    ids=list(idx);ids[n]=arm
    rows=list(m.rows)
    for part,j in zip(m.groups,ids,strict=True):rows.extend(part[j])
    nxt=[(i,shift[id(v)])for i,v in enumerate(rows)if id(v)in shift]
    return rows,nxt
def raw(rows,changes,k):
    new=list(rows)
    for i,d in changes:new[i]=new[i]+(k-old)*d
    return new
def survey(knees):
    import warnings,numpy as np
    from scipy.sparse import csr_matrix
    from scipy.optimize import linprog
    warnings.simplefilter('ignore')
    m,x=combined()
    idx=select(m,x)
    n,shift=moves(m,idx)
    print('H groups',len(shift),'denyH',idx[n],flush=True)
    for arm in (4,5):
        rows,nxt=subproblem(m,idx,n,shift,arm)
        j=next(i for i,r in enumerate(rows)if r is m.groups[n][arm][0])
        for s in knees:
            k=F(s)
            R=raw(rows,nxt,k)
            dense=np.zeros((len(R),len(x)))
            for i,row in enumerate(R):
                for h,v in row.items():dense[i,h]=v
            q=dense[j].copy()
            dense[j]=0.
            res=linprog(-q[1:],A_ub=csr_matrix(-dense[:,1:]),b_ub=dense[:,0],bounds=(0,100),method='highs-ds',options=dict(threads=1,presolve=True,dual_feasibility_tolerance=1.e-10,primal_feasibility_tolerance=1.e-10))
            if res.success:
                v=np.r_[1.,res.x]
                print(arm,s,'slack/m',float((q@v)/v[1]),'D',v[4]/v[1]-1,'C',v[3]/v[1]-1,'goal',v[5]/v[1],flush=True)
            else:print(arm,s,'lost',res.message,flush=True)
if __name__=='__main__':survey(sys.argv[1:])
