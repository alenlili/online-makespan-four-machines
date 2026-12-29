"""Use a disjunctive infeasibility certificate for an actual online choice.

Each row or group involves known values and at most one private continuation.
All known and private variables are nonnegative and at most 100 times the unit.
"""
from bridge840 import root,path,F,alpha,R,q,coupled,coarse,total,json,Row
from highest import SUBTREES,plane,common,assignment,initial,add_lower
from ybridge840 import YProject,W
from functools import lru_cache

@lru_cache(None)
def file(name):
    f=path/'highest.json' if name=='highest' else root/'docs'/(name+'.json')
    return json.loads(f.read_bytes())

def restrict(model,proof,known,side):
    """Return one impossible side, and the subproof for that side.
    Known is a dict by variable name. Side classifies as-yet-unseen variables.
    Shared-only rows may be credited to either side. Shared disjunctions need
    only one true alternative, and are assigned wholesale to side 0.
    """
    rows,gs=model.enumerate_rows()
    fixed={i:F(known[k]) for i,k in enumerate(model.names) if k in known}
    unit=fixed[0]
    if not unit or min(fixed.values())<0 or max(fixed.values())>100*unit:return 0,None
    def owner(row):
        keys={side(model.names[i]) for i in row if i not in fixed}
        assert len(keys)<=1 and keys.issubset({0,1})
        return next(iter(keys),None)
    who=[owner(row) for row in rows]
    groupowner=[]
    for group in gs:
        labels={who[i] for alt in group for i in alt}-{None}
        assert len(labels)<=1
        g=next(iter(labels),0)
        groupowner.append(g)
        for alt in group:
            for i in alt:who[i]=g
    def ub(part):
        row=total(w*rows[i] for i,w in part)
        return sum(v*fixed.get(i,100*unit if v>0 else 0) for i,v in row.items())
    def rec(node):
        label,kids=node
        if label=='cut':
            cuts=[[],[]]
            for i,w in kids:cuts[who[i] or 0].append((i,w))
            for n,z in enumerate(cuts):
                if ub(z)<0:return n,('cut',z)
            raise ValueError('No strictly negative cut at the given observation')
        g=groupowner[label]
        own=[]
        for child in kids:
            s,sub=rec(child)
            if s!=g:return s,sub
            own.append(sub)
        return g,(label,own)
    return rec(proof)

def ysecond(info,p):
    m,seen,tag,projection=info
    if projection is None:return 0
    known=dict(seen)
    known[['y21','y22'][tag]]=p
    known[['y22','y21'][tag]]=0  # The discarded subtree is no longer in the projection.
    return restrict(m,projection,known,lambda n:int(n[:2] in ('12','21')))[0]

def ordinary_third(j,values,Q,g,r,x,y,z):
    m=coupled(j,j==2)
    H=values[j]+x;J=values[0]+y
    seen=dict(zip(m.names[:10],(*values,Q,g,r,x,y,z),strict=True))
    seen.update(C=min(H,J),D=max(H,J))
    return 1-restrict(m,file('bridge840')[str(j)+'/joint'],seen,lambda n:int(n.startswith('second/')))[0]

def second_target(values,Q,x,y):
    """Dispatch to a certificate on the two possible X3 choices."""
    a,b,c,g=map(F,values)
    E=a+g-R/4*(a+b+c+g)
    N=2*(a-E)
    if Q<N+b-a:
        return 2,('coarse',1 if Q>=F('1.5')*a else 2)
    if g<=alpha*a:return 2,('coarse',3)
    delta=Q-N
    base=F('.002049')*a
    e=g-F('1.056798')*a
    f=g-F('1.0567978')*a
    V=F('.0020484')*a-F('.86642')*(c-a)
    B=b-a
    caps=[base-F('.2')*(c-a),base+F('.6')*e,base-F('.1')*e,V+F('.68')*B,
          V+F('.515')*B,V+F('.17')*B+F('.6')*f,V+F('.0000006')*a+F('1.4')*B-F('1.5')*f]
    for i,u in enumerate(caps):
        if delta>=u:return 2,('base',i)
    point=[a,b,c,g,Q,x,y]
    for k in range(2):
        if plane(k,2).dot(point)<=0:
            j=next(j for j in (0,1,2) if plane(k,j).dot(point)<=0)
            return j,('plane',k)
    return 2,None
def trigger(values,Q,x,y):
    j,target=second_target(values,Q,x,y)
    return (1,2,0)[j],(j,target,tuple(values),Q,x,y)
def special_third(info,lo,hi,tall,increment,z):
    j,target,values,Q,x,y=info
    if target is None:return 0
    H=x+values[2]
    J=y+values[(1,3,0)[j]]
    assert tall==max(H,J)+increment
    sel=(int(H<J),int(lo+z>tall),int(hi+z>tall))
    tag=''.join(map(str,sel))
    kind,k=target
    if kind=='coarse':
        m=coarse(k,sel,k!=3)
        proof=file('bridge840')[f'C/{tag}/{k}']
    elif kind=='base':
        m=add_lower(initial(k,assignment(sel),False),SUBTREES[2])
        proof=file('highest')[f'{tag}/base/{k}']
    elif kind=='plane':
        m=common(k,j,sel)
        proof=file('highest')[f'{tag}/{k}/{j}']
    else:raise ValueError(kind)
    left,right=SUBTREES[j]
    prefix=left[:2]
    seen=dict(zip(m.names[:7],(*values,Q,x,y),strict=True))
    seen['x'+prefix]=z
    seen['extra'+prefix]=increment
    return restrict(m,proof,seen,lambda n:int(n=='x'+right[:3] or right in n))[0]
