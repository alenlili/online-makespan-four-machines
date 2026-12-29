"""Stable joint lower bound with full integer tails, based directly on mk55c."""
# Adapted from the joint lower-bound construction. No external inputs.
from pathlib import Path
from itertools import permutations
import sys,json,gzip
from hashlib import sha256
from fractions import Fraction as F
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here.parent/'tools/src'))
from build_mark55d import rebuild
from verify_rise import solve
file=here/'mk55joint.json.gz'
digest='0e1bbd9253bc75dd355d61e63f2ee6c17712ee5e69f9f0c0c9b51285f666f5c3'
target=F(3521550838293073156,2032244058669885625)
seed=F(173283854528669,100000000000000)
packed_hash='c772c881b020cf7a529b253b3e6512d9337a460dada9456b0b22cb3cc4ae036d'
raw_hash='1fcf4ae994f56de560bee43e0cb41ee49865e212e16f90ff219951817cc96889'

def check(emit=None):
    raw=(here/'edits_joint.json.gz').read_bytes()
    assert sha256(raw).hexdigest()==packed_hash
    change=json.loads(gzip.decompress(raw))
    assert tuple(map(len,change[1:]))==(2162,1884,34,1650)
    tree=rebuild(change)
    assert F(tree[0])==seed<target
    assert target>F(3519579567575406449,2031106468241763781)+F(5,10**9)
    printed=json.dumps(tree,separators=(',',':')).encode()
    assert sha256(printed).hexdigest()==raw_hash
    print('threshold',seed,'raw bytes',len(printed),'sha256',raw_hash)
    assert solve(tree,target,(12379,6912,30137))==[('1847',2,1,5)]
    z=tree[2]['1847'][2][5][2]
    assert z==2032244058669885625 and z*target==3521550838293073156
    print('sharp last job',z,'online',int(z*target))
    data=file.read_bytes()
    assert sha256(data).hexdigest()==digest and gzip.decompress(data)==printed
    parents={tuple(sorted(v+x*(j==i) for j,v in enumerate(H)))for x,_,H,kids in tree[1].values()for i,n in enumerate(kids)if n==1847}
    assert len(parents)==1
    A=parents.pop()
    x,Y,W=tree[2]['1847']
    sharp=[]
    for order in permutations(range(4)):
        i=min(order[0],2)
        j=min(1,[k for k in range(4)if k!=order[0]].index(order[1]))
        r,e,u=W[2*i+j][:3]
        a=list(A)
        for k,t in zip(order,(x,Y[i],r,e),strict=True):a[k]+=t
        for k,h in enumerate(a):
            assert h+u>=target*u
            if h+u==target*u:
                assert (h,u)==(1489306779623187531,z)
                sharp.append((''.join(map(str,order)),k))
    assert sharp==[('2103',0),('2103',2),('2130',2),('2301',0),('2301',2),('2310',2),('3102',0),('3201',0)]
    print('1847 all 96 last replies, tight',sharp)
    gain=target-F(3552290202310661029,2049983375608668702)
    gap=F(173284071,10**8)-target
    assert gain>F(397,10**11) and gap==F(703876117296967007,325159049387181700000000)
    print('gain',gain,'gap',gap)
    if emit:
        with Path(emit).open('xb') as f:f.write(gzip.compress(printed,mtime=0))

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    check(*sys.argv[1:])
