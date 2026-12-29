"""Exact row builder for the eight tests at .73284070. Start in a fresh interpreter."""
from packet70 import parameters,folder,p,rk,json,gzip,sha256,F,sys,top,lru_cache
import support70 as hull
import joint_table71 as jt
from independent8408 import integer_rows
from collections import Counter
def trim(z):
    p=rk.p
    H,m,b,c,g,Q=[p.at(z,n)for n in z.names[:6]]
    T=m+b+c+g
    S=1+p.target
    q0=F('1.72')
    E=m+g-p.R/4*T
    Es=m+g-S/4*T
    assert p.R==F('1.73284') and S==F('1.73284070') and p.alpha==F('1.0093714')
    assert all(r in z.rows for r in (b-m,c-b,g-c,F('1.11')*m-g))
    assert 1-S*3/4<0 and F('2.11')-S*F('4.33')/4>F('.234')
    assert (S-p.R)*F('4.33')/4<F('0.000001')
    assert q0+F('.000001')<min(F('1.5')+F('.234'),1+F(68,93)/p.alpha)
    j=z.tags.index('pairU')
    assert z.groups[j]==[[Q-m-b+2*Es],[Q-F('1.5')*m],[Q-(1+F(68,93)/p.alpha)*m+Es]]
    z.ge(q0*m-Q-Es,Q-m-b+2*Es)
    z.groups.pop(j);z.tags.pop(j)
    for key in ('earliest','skip','denyH'):
        g0=z.groups[z.tags.index(key)]
        assert g0[:2]==[[Q-F('1.50')*m],[Q-(1+F(68,93)/p.alpha)*m+E]]
        del g0[:2]
    return H,m,b,c,g,Q


@lru_cache(None)
def align():
    # Preserve the ten labels as supporting directions, not as combinatorial facets.
    pts=set().union(*hull.eh.corners(p))
    updated=[]
    for row in json.loads(hull.ev.file.read_bytes()):
        def intercept(v):
            return -(hull.eh.dot(row[1:],v[1:])//v[0])
        updated.append([max(map(intercept,pts)),*row[1:]])
    assert len(updated)==10 and len(set(map(tuple,updated)))==10
    hull.eh.validate(p,updated)
    return updated
@lru_cache(None)
def enable():
    parameters()
    jt.trim=trim
    def load(which):
        assert which is p and p.target==F('.73284070')
        return align()
    hull.ev.get=load
def model(mode,entries):
    enable()
    return jt.rebuild(mode,entries)
def audit(mode,entries,nodes):
    z,opts,n=model(mode,entries)
    org=jt.dag.model
    try:
        jt.dag.model=lambda c,b:(z,opts,n)
        a=mode if mode in ('low','near_low','high') else 'outside'
        return jt.dag.verify(a,[entries,nodes])
    finally:jt.dag.model=org
def inspect(mode):
    entries,nodes,_,_=jt.read(mode)
    z,opts,n=model(mode,entries)
    rows,groups,den=integer_rows(z)
    bad=0;direct=0;group=0;worst=0
    for k,part in nodes:
        if k=='cut':
            direct+=1
            if max(i for i,v in part)>=len(rows):
                bad+=1
                continue
            v=[0]*len(z.names)
            for i,w in part:
                for j,x in rows[i]:v[j]+=w*x
            e=v[0]+100*sum(max(0,h)for h in v[1:])
            if e>=0:bad+=1;worst=max(worst,e)
        elif len(part)!=len(groups[k]):group+=1
    print(mode,len(z.rows),len(groups),'mismatch',group,'invalid',bad,'of',direct,'worst',float(F(worst,den*10**15)),flush=True)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    for mode in sys.argv[1:]or jt.cases:inspect(mode)
