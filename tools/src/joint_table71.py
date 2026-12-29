"""Single non-mutating loader for all eight non-L cases at R=1.73284071."""
from pathlib import Path
from functools import lru_cache
from fractions import Fraction as F
from hashlib import sha256
import gzip,json,sys
import dag_slim71 as dag
from dag_slim71 import rank as rk, root, address
from ordinary71 import trim
from height_rank71 import normalize
from slim_rows71 import strengthen
from direct_rows71 import insert
import event_full71 as faces, route_hull71 as height
p=rk.p
a=rk.a
cases=('roof','o0','o1','o3','o4','low','near_low','high')
spec={
 'roof':('roof_outside_43_25.gz','7cccd3b404fd850a386e8e4bb7dca3de8ee6a7e63b17d1b3533ca20a4fcee312'),
 'o0':('ordinary_o0_01f+20f.gz','98697624f173184726d857422fce239c1a5c774610a4d129d831b39ccccf0576'),
 'o1':('ordinary_o1_none.gz','b8c102c101026bf9c6fcdb433267ece60295ec33a50ca5057ae38e51b9780a6c'),
 'o3':('cover_f3_none.gz','9f6d41ea6b3e02c21de8d1e1694748d7d4eb39f8a649bc9e706f718c1e5fafd8'),
 'o4':('cover_f4_none.gz','b03e40a0be18b89f2f7fbfdf235165bb9d8bcfcd198eb1b8fc1051812765ed09'),
 'low':('dag_low.json.gz','beac1cd1f93653825d2480e983f40020d823ce987d29226e5584ae3e60a24c6a'),
 'near_low':('dag_near_low.json.gz','512042fda5f50851df128e731db34a86eef70fee0d88973df4457292d4747127'),
 'high':('jb_high_direct.gz','545d312a6e32546f9dc4062c366aa948dd7e7d8766d39a8b4e4c4b548c992be2')}
def select(switched,H,m,b,c,g,Q):
    if switched:
        if g>F('1.054')*m:return 'high'
        return 'near_low'if c-b<rk.fence*m else 'low'
    E=m+g-(1+p.target)/4*(m+b+c+g)
    if Q+E>=F('1.72')*m:return 'roof'
    if m<=F('.135')*H:return 'o0'
    if m>=F('.145')*H:return 'o1'
    if c-b<=rk.floor*m:return 'o3'
    # Any earlier switch failure with g>1.11m is inadmissible for a true event.
    # Thus inside the remaining range c-b>=roof*m, unless all paths are already safe.
    return 'o4'
def read(mode):
    name,digest=spec[mode]
    raw=(root/name).read_bytes()
    assert sha256(raw).hexdigest()==digest
    body=json.loads(gzip.decompress(raw))
    if mode=='high':
        v,case,h,stats,nodes=body
        assert (v,case,h)==('both','eh01_h00','906c5f26d3ab8920b849f37297ebec1c63e88c7276c4f322bd60ce31b5ab3546')
        return [],nodes,h,stats
    if mode=='roof':
        t,nodes=body
        assert F(t)==F(43,25)
        return [],nodes,None,[0,0,1081,461,4060,'6491296987335080714988311/6431000000000000000000000000000']
    check,stats=json.loads((root/name.replace('.json.gz','.gz')).with_suffix('.verified').read_bytes())
    # The two low packets have the suffix .json.gz but their notes end in .verified.
    assert digest==check
    b,nodes=([],body) if mode in ('o0','o1') else body
    return b,nodes,None,stats
def shared(mode):
    alt=mode in ('low','near_low','high')
    z=rk.rank_model(mode=mode) if alt else rk.outside()
    H,m,b,c,g,Q,y=[p.at(z,k)for k in z.names[:7]]
    if mode=='high':
        near=rk.rank_model(mode='near_high')
        assert z.names==near.names and z.tags==near.tags and z.groups==near.groups
        assert z.rows[:-3]==near.rows[:-3]
        assert z.rows[-3:]==[c-b-rk.fence*m,rk.roof*m-c+b,g-F('1.054')*m]
        assert near.rows[-3:]==[c-b-rk.floor*m,rk.fence*m-c+b,g-F('1.054')*m]
        z.rows[-3]=near.rows[-3]
    tags=rk.sides if alt else a.tags
    for t in tags:
        V,J,S,A,B,C,L=[p.at(z,t+k)for k in ('V','J','S','a','b','c','Q')]
        D=L-2*A+J+S
        z.ge(2*(C-A)-S+V,2*D-J+V)
        z.group(t+'first pair',[[2*D-S+V],[L-A-B+V+S]])
    a.complete(z,tags)
    for t in tags:strengthen(z,t,p)
    if mode.startswith('o'):
        trim(z)
        i=z.tags.index('outside')
        z.ge(*z.groups.pop(i)[int(mode[1])])
        z.tags.pop(i)
    return z,tags
def rebuild(mode,entries):
    z,tags=shared(mode)
    sy=a.six()
    normalize(sy,p)
    if mode in ('o3','o4','high'):
        assert faces.attach(z,p,tags,'g')==10*len(tags)
        assert faces.attach(sy,p,[t+'/'for t in height.read()],'d')==60
    if mode=='high':
        assert height.attach(sy,p)==28
        for t in ('01/','00/'):insert(z,t,sy,a,p,('rank',))
    if mode=='o0':
        for t in ('01/','20/'):insert(z,t,sy,a,p)
    if mode=='roof':
        insert(z,'01/',sy,a,p,('rank',))
        H,m,b,c,g,Q=[p.at(z,k)for k in z.names[:6]]
        z.ge(Q+m+g-(1+p.target)/4*(m+b+c+g)-F(43,25)*m)
    meta=[];count=[0]
    for t,tree,w in entries:
        assert t in tags
        lines=p.projection(sy,tree,count)
        a.apply_proof(z,t,a.core(lines,10**12))
        meta.append((sy,tree,lines))
    return z,meta,count[0]
def decode(nodes):
    result=[]
    for k,v in nodes:
        result.append((k,v if k=='cut' else [result[i]for i in v]))
    return result[-1]
@lru_cache(None)
def decision(mode):
    entries,nodes,fp,stats=read(mode)
    z,_,n=rebuild(mode,entries)
    assert n==stats[1] and len(nodes)==stats[2]
    if fp:assert address(z,root).name==fp
    return z,decode(nodes)
def verify(mode):
    entries,nodes,fp,expect=read(mode)
    z,meta,n=rebuild(mode,entries)
    mark=address(z,root).name
    if fp:assert mark==fp
    original=dag.model
    try:
        dag.model=lambda c,b:(z,meta,n)
        name=mode if mode in ('low','near_low','high') else 'outside'
        stats=dag.verify(name,[entries,nodes])
    finally:dag.model=original
    assert stats==expect,(stats,expect)
    print('model',mode,mark,flush=True)
    return stats
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    for mode in sys.argv[1:] or cases:verify(mode)
