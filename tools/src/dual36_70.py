"""A branch-independent relaxation of the endpoint labels and dual cuts under the split-slope peak."""
from bridge36_70 import *
from repaircut import sumrows,margin,find_cut
from independent8408 import integer_rows
from collections import Counter
def prepare_b():
    z,k,picks,_=prepare()
    import newh70 as nh
    from table70 import align,hull
    nh.enable('b')
    align.cache_clear()
    hull.eh.corners.cache_clear()
    m=make(tags)
    assert m.tags==z.tags and m.names==z.names
    for i,t in enumerate(m.tags):
        if t.endswith('/tilt'):assert picks[i]<2
    return m,k,picks
def arrays(m,k,idx):
    raw,groups=m.enumerate_rows()
    base=list(range(len(m.rows)))
    rev={}
    for j,choices in enumerate(groups):
        if j!=k:
            r=choices[idx[j]]
            base.extend(r)
        for a,span in enumerate(choices):
            for i in span:rev[i]=(j,a)
    return raw,groups,base,rev
def derive(m,k,idx):
    from fast71 import Fast
    from collections import defaultdict
    s=Fast(m,defaultdict(list),1000)
    rows,groups,base,rev=arrays(m,k,idx)
    order=[4,5,0,1,2,3]
    proofs={};common=set()
    def cut(body):
        try:res=s.lp(body)
        except ArithmeticError:
            s.options['presolve']=True
            try:res=s.lp(body)
            finally:s.options['presolve']=False
        if res['fun']<1.e-10:return
        mult=[[i,round(-a*10**17)]for i,a in zip(body,res['lambda'],strict=True)if a<-1.e-16]
        return find_cut(rows,mult)
    for j in order:
        rr=groups[k][j]
        combo=cut([i for i in base if i not in rev or rev[i] in common]+rr)
        if combo is None:combo=cut(base+rr)
        if combo is None:
            print('unresolved',j,flush=True)
            continue
        uses={rev[i]for i,w in combo if i in rev and rev[i][0]!=k}
        common.update(uses)
        print('found',j,len(combo),len(uses),len(common),float(margin(sumrows(rows,combo))/10**17),flush=True)
        proofs[str(j)]=combo
    return proofs
def check(z,k,idx,data):
    assert z.tags[k]=='denyH'and len(z.groups[k])==6
    rows,groups,base,rev=arrays(z,k,idx)
    involved=set()
    assert set(data)==set(map(str,range(6)))
    for j,branch in enumerate(groups[k]):
        parts=data[str(j)]
        assert len(parts)>0 and all(type(i)is type(w)is int and w>0 and (i in base or i in branch)for i,w in parts)
        bound=margin(sumrows(rows,parts))
        assert bound>0
        used={rev[i]for i,w in parts if i in rev and rev[i][0]!=k}
        involved.update(used)
        print('denyH',j,'multipliers',len(parts),'needed',len(used),'margin',float(bound/10**17))
    assert all(idx[j]==a for j,a in involved)
    print('fixed',len(involved),'free',len(groups)-1-len(involved))
    for j,a in sorted(involved):print(j,z.tags[j],a)
    return involved
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    path=folder/'peakb/dual36.gz'
    m,k,ix=prepare_b()
    if sys.argv[1:]==['create']:
        data=derive(m,k,ix)
        raw=gzip.compress(json.dumps(data,separators=(',',':')).encode(),mtime=0)
        if len(data)!=6:
            print('partial cuts',sorted(data))
            path=folder/'peakb/partial36.gz'
        with path.open('xb')as f:f.write(raw)
    if path.name=='dual36.gz':
        buf=path.read_bytes()
        check(m,k,ix,json.loads(gzip.decompress(buf)))
        print('sha256',sha256(buf).hexdigest())
