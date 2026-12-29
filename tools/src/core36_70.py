"""Translate the peak-b exclusion back to the original four Z routes, with no cross-route equality."""
from dual36_70 import *
from blocked70 import high
from independent8408 import integer_rows
def transfer():
    big,k,ix=prepare_b()
    z,sy=high()
    from collections import defaultdict
    rows,groups,base,rev=arrays(big,k,ix)
    proof=json.loads(gzip.decompress((folder/'peakb/dual36.gz').read_bytes()))
    r,g=z.enumerate_rows()
    tag=z.tags.index('denyH')
    def form(m,row):return tuple(sorted((m.names[j],v)for j,v in row.items()if v))
    usual={form(z,h):j for j,h in enumerate(z.rows)}
    pending=defaultdict(list)
    for i,choices in enumerate(g):
        for d,part in enumerate(choices):
            for item in part:pending[form(z,r[item])].append((i,d,item))
    new={};assign={}
    for a,combo in proof.items():
        fresh=[]
        for i,w in combo:
            key=form(big,rows[i])
            if key in usual:j=usual[key]
            else:
                matches=pending[key]
                if not matches:raise LookupError((rev.get(i),key))
                matches=[(j,d,b)for j,d,b in matches if d==(int(a) if j==tag else assign.get(j,d))]
                if i in rev:
                    oldgroup,choice=rev[i]
                    matches=[(j,d,b)for j,d,b in matches if z.tags[j]==big.tags[oldgroup]and d==choice]
                else:raise LookupError('unmatched unconditional row')
                assert matches,(i,key,rev.get(i))
                v,d,j=next((u for u in matches if u[0]in assign),matches[0])
                if v!=tag:assign[v]=d
            assert key==form(z,r[j])
            fresh.append((j,w))
        new[a]=fresh
    payload=[sorted(assign.items()),new]
    raw=gzip.compress(json.dumps(payload,separators=(',',':')).encode(),mtime=0)
    with (folder/'peakb/core4_min.gz').open('xb')as f:f.write(raw)
    return z,raw
def verify_core(z,packet):
    from packet70 import vc
    vc.zlocal(z,True)
    rows,groups,den=integer_rows(z)
    assigned,d=packet
    k=z.tags.index('denyH')
    assert set(d)==set(map(str,range(6)))and len(groups[k])==6
    free=set(range(len(z.rows)))
    assert len(assigned)==len(dict(assigned))and k not in dict(assigned)
    for i,a in assigned:
        assert type(i)is type(a)is int and 0<=i<len(groups)and 0<=a<len(groups[i])
        free.update(groups[i][a])
    needed=set()
    for j,b in enumerate(groups[k]):
        present=free.union(b)
        sums=[0]*len(z.names)
        for i,mul in d[str(j)]:
            assert type(i)is type(mul)is int and i in present and mul>0
            needed.add(i)
            for col,h in rows[i]:sums[col]+=mul*h
        diff=-sums[0]-100*sum(max(0,v)for v in sums[1:])
        assert diff>0
        print('denyH',j,len(d[str(j)]),str(F(diff,den*10**17)),float(F(diff,den*10**17)))
    assert all(needed.intersection(groups[i][a])for i,a in assigned)
    assert all(needed.intersection(choice)for choice in groups[k])
    print('four routes',len(z.names),len(z.rows),len(groups),'fixed',len(assigned),'free',len(groups)-1-len(assigned))
    print('covered tags',sorted({z.tags[i][:2]for i,a in assigned if '/live/'in z.tags[i]}))
    for i,a in assigned:print(i,z.tags[i],a)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    if sys.argv[1:]==['create']:z,raw=transfer()
    else:
        import newh70 as nh
        nh.enable('b')
        z,_=high()
        raw=(folder/'peakb/core4_min.gz').read_bytes()
    verify_core(z,json.loads(gzip.decompress(raw)))
    print('sha256',sha256(raw).hexdigest())
