"""Validate a whole conditional branch using one explicit observed inequality."""
from dag_direct71 import *
import dag_slim71 as dag

def extract(index):
    def subroot(m,archive):
        assert archive.parent.name==address(m,archive.parent.parent).name
        bank=decode(json.loads(gzip.decompress(archive.read_bytes())))
        k=m.tags.index('pairU')
        branch=m.enumerate_rows()[1][k][index]
        return next(t for i in branch for t,u,b in bank[i] if u<=set(branch) and k not in b)
    dag.root_proof=subroot

def load_shift(index):
    base=dag.model
    def stronger(mode,b):
        z,opts,c=base(mode,b)
        k=z.tags.index('pairU')
        a,d,e,g,Q=[rank.p.at(z,n)for n in z.names[1:6]]
        assert mode=='outside'
        E=a+g-(1+rank.p.target)/4*(a+d+e+g)
        cond=(Q-a-d+2*E,Q-F('1.5')*a,Q-(1+F(68,93)/rank.p.alpha)*a+E)[index]
        assert z.groups[k][index]==[cond]
        z.ge(cond)
        return z,opts,c
    return stronger

def fixed(mode,index,build):
    assert 0<=index<3
    root.mkdir(exist_ok=True)
    f=root/f'pair{index}_{mode}.json.gz'
    record=root/f'pair{index}_{mode}.verified'
    if build:
        assert not f.exists()and not record.exists()
        folder=home/'tools/tmp/pre_8407100'/('pool_'+mode+'_direct5')
        b=json.loads(sorted(folder.glob('*.json'))[-1].read_bytes())
        extract(index)
        b,nodes=compact(mode,b)
        z,_,_=model(mode,b)
        cond=z.tags.index('pairU')
        row,=z.enumerate_rows()[1][cond][index]
        n=len(z.rows)
        for k,items in nodes:
            assert k!=cond
            if k=='cut':
                for item in items:
                    i,w=item
                    item[0]=n if i==row else i+int(i>=n)
        raw=gzip.compress(json.dumps([b,nodes],separators=(',',':')).encode(),6,mtime=0)
    else:raw=f.read_bytes()
    dag.model=load_shift(index)
    result=dag.verify(mode,json.loads(gzip.decompress(raw)))
    digest=hashlib.sha256(raw).hexdigest()
    print('extra assumption',index,'bytes',len(raw),'SHA256',digest,flush=True)
    if build:
        with f.open('xb')as file:file.write(raw)
        with record.open('xb')as file:file.write(json.dumps([digest,result],indent=2).encode())
    else:assert [digest,result]==json.loads(record.read_bytes())

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    mode=sys.argv[1]
    assert mode in modes and sys.argv[3:] in ([],['build'])
    enable(mode)
    fixed(mode,int(sys.argv[2]),bool(sys.argv[3:]))
