"""Build a small self-contained DAG from validated subtrees. No numerical input needed to replay."""
from slim_replay71 import *
from batch_memo71 import address,decode
from repaircut import find_cut
from independent8408 import integer_rows
from collections import defaultdict
from math import gcd
import gzip

def model(mode,b):
    getter=rank.file
    stat=[0]
    try:
        def file(k):
            assert k=='joint_'+mode and mode in modes
            return dict(trees=[(x,t)for x,t,v in b],seeds=[v for x,t,v in b],proof=None)
        rank.file=file
        z,opts,_,_=rank.joint(mode,stat)
    finally:rank.file=getter
    return z,opts,stat[0]

def root_proof(m,archive):
    assert archive.parent.name==address(m,archive.parent.parent).name
    bank=decode(json.loads(gzip.decompress(archive.read_bytes())))
    for k,choices in enumerate(m.enumerate_rows()[1]):
        children=[]
        for branch in choices:
            winner=next((t for i in branch for t,u,b in bank[i] if u<=set(branch)and k not in b),None)
            if winner is None:break
            children.append(winner)
        else:
            print('root',k,m.tags[k],len(children),flush=True)
            return [k,children]
    raise ValueError('cache lacks a complete root')

def compact(mode,obs):
    z,_,_=model(mode,obs)
    where=home/'tools/tmp/pre_8407100/cache_slim5'
    loc=address(z,where)
    tree=root_proof(z,sorted(loc.glob('*.json.gz'))[-1])
    base=len(z.groups)-len(obs)
    used=set()
    seen=set()
    def collect(t):
        if id(t) in seen:return
        seen.add(id(t))
        k,v=t
        if k=='cut':return
        if k>=base:used.add(k-base)
        for c in v:collect(c)
    collect(tree)
    keys=sorted(used)
    b=[obs[i] for i in keys]
    y,_,_=model(mode,b)
    r,g=z.enumerate_rows()
    s,h=y.enumerate_rows()
    assert z.rows==y.rows
    remap={i:i for i in range(len(z.rows))}
    groups={i:j for j,i in enumerate([*range(base),*(base+u for u in keys)])}
    for i,j in groups.items():
        for x,q in zip(g[i],h[j],strict=True):
            remap.update(zip(x,q,strict=True))
    assert all(r[i]==s[j]for i,j in remap.items())
    nodes=[]
    visited={}
    fixed=0
    def emit(t):
        nonlocal fixed
        if id(t) in visited:return visited[id(t)]
        k,v=t
        if k=='cut':
            parts=find_cut(r,v)
            fixed+=parts is not v
            data=['cut',[[remap[i],w]for i,w in parts]]
        else:data=[groups[k],[emit(c)for c in v]]
        result=visited[id(t)]=len(nodes)
        nodes.append(data)
        return result
    last=emit(tree)
    assert last+1==len(nodes)
    print('observations',len(obs),len(b),'nodes',len(nodes),'repaired',fixed,flush=True)
    return [b,nodes]

def verify(mode,packet):
    b,nodes=packet
    assert type(nodes)==list and len(nodes)>0
    z,opts,projected=model(mode,b)
    check.zlocal(z,mode!='outside')
    valid=rank.a.tags if mode=='outside' else rank.sides
    count=0
    for (label,t,obs),(sy,branch,support) in zip(b,opts,strict=True):
        assert label in valid and t==branch and len(obs)==7
        check.ylocal(sy)
        projections=replay(sy,t,True)
        assert set(projections)=={tuple(r.get(i,0)for i in range(7)) for r in support}
        domcheck(projections,rank.a.core(support,10**12),rank.p)
        count+=len(projections)
    assert count==projected
    rows,groups,den=integer_rows(z)
    need=[]
    used=[]
    nleaves=[]
    mar=None
    cuts=0
    for k,items in nodes:
        assert type(items)==list and items
        if k=='cut':
            want={i for i,w in items if i>=len(z.rows)}
            touched=set()
            co=[0]*len(z.names)
            for i,w in items:
                assert type(i)==type(w)==int and 0<=i<len(rows) and w>0
                for j,r in rows[i]:co[j]+=w*r
            delta=-co[0]-100*sum(max(0,v)for v in co[1:])
            assert delta>0
            mar=min(mar or delta,delta)
            total=1
            cuts+=1
        else:
            assert type(k)==int and 0<=k<len(groups)
            want=set()
            touched={k}
            total=0
            for part,n in zip(groups[k],items,strict=True):
                assert type(n)==int and 0<=n<len(need) and k not in used[n]
                want.update(need[n]-set(part))
                touched.update(used[n])
                total+=nleaves[n]
        need.append(want);used.append(touched);nleaves.append(total)
    assert not need[-1] and cuts>0
    gap=F(mar,den*10**15)
    print(mode,'trees',len(b),'projected',projected,'nodes',len(nodes),'cuts',cuts,
          'expanded leaves',nleaves[-1],'margin',gap,float(gap),flush=True)
    return [len(b),projected,len(nodes),cuts,nleaves[-1],str(gap)]

def execute(mode,build,prefix='dag_',suffix='_slim5'):
    f=root/(prefix+mode+'.json.gz')
    stat=root/(prefix+mode+'.verified')
    if build:
        assert not f.exists() and not stat.exists()
        path=home/'tools/tmp/pre_8407100'/('pool_'+mode+suffix)
        b=json.loads(sorted(path.glob('*.json'))[-1].read_bytes())
        raw=gzip.compress(json.dumps(compact(mode,b),separators=(',',':')).encode(),6,mtime=0)
    else:raw=f.read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    result=verify(mode,json.loads(gzip.decompress(raw)))
    print('bytes',len(raw),'SHA256',digest,flush=True)
    if build:
        root.mkdir(exist_ok=True)
        with f.open('xb') as file:file.write(raw)
        with stat.open('xb') as file:file.write(json.dumps([digest,result],indent=2).encode())
    else:assert [digest,result]==json.loads(stat.read_bytes())

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    enable_slim()
    mode=sys.argv[1]
    assert mode in modes and sys.argv[2:] in ([],['build'])
    execute(mode,bool(sys.argv[2:]))
