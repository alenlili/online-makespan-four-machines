"""Exact rows for the post-X continuation of q*=.73284070, in a fresh interpreter."""
from newpacket70 import *
from independent8408 import replay
from functools import lru_cache
import verify8407100 as vc
gates=folder/'gates.gz'
names=('Y','Y2','C0','C1','C2','C3','area')
def freeze():
    data={k:json.loads((top/'tools/tmp/gates70'/(k+'.json')).read_bytes())[:2]for k in names}
    raw=gzip.compress(json.dumps(data,separators=(',',':')).encode(),6,mtime=0)
    with gates.open('xb')as f:f.write(raw)
    print('stored',len(raw),sha256(raw).hexdigest())
def amend(t,patch):
    n=0
    def rec(u):
        nonlocal n
        if u[0]=='cut':
            n+=1
            if str(n)in patch:u[:]=patch.pop(str(n))
        else:
            for x in u[1]:rec(x)
    rec(t)
    assert not patch
@lru_cache(None)
def parameters():
    doc=install()
    data=json.loads(gzip.decompress(gates.read_bytes()))
    assert [data[k][0]for k in names]==[79518,62421,0,0,44138,30707,57203]
    for k in names:amend(doc[k],data[k][1])
    p.r=q=F('.0071075118');p.gamma=1+q
    h=p.p0
    p.curves=((1+q/h-1/p.gamma,h/p.gamma-1+1/h),(q*(1/h+1/(h-1)),h/(h-1)-1+1/h))
    a=rk.a
    old=a.cap
    a.area_bound+=F(57203,10**10)
    def cap():
        m=old()
        m.rows[-1]=m.rows[-1]-F(57203,10**10)*p.at(m,'W1')
        return m
    a.cap=cap
    for i in (2,3):
        v,*tail=p.caps[i]
        p.caps[i]=tuple([v+F(data['C'+str(i)][0],10**10),*tail])
    return doc
def check():
    doc=parameters()
    print('gates digest',sha256(gates.read_bytes()).hexdigest())
    vc.checks(p,'.00190_.0585_1.40193_.05302_.6+.021+2.72+.057469')
    vc.comparisons()
    assert F('.73284')<p.target==F('.73284070')<F('.733')
    assert 4*p.target>F('3.12')*(9-11*p.target)>0 and 3>p.target*(1+p.target)
    assert p.r*F('2.29')<F('.007862')*p.W[2] and p.spread()<F('.01175')
    assert F('.8')+F('.1915')*p.gamma<1 and 1/p.gamma-F('.1915')>F('.1915')
    assert p.gamma-F('.1')<F('.92')and F(7,60)>F('.116')and 2*F('.1915')*p.gamma<F('.39')
    total=0
    for k in names:
        if k=='area':m=rk.a.cap()
        elif k.startswith('C'):m=p.capmodel(int(k[1]))
        else:m=p.ymodel(k=='Y2')
        n,margin=replay(m,doc[k])
        print(k,n,margin,float(margin))
        total+=n
    print('seven gates',total,'width',p.r,'area',rk.a.area_bound,'caps',*[z[0] for z in p.caps])
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    if sys.argv[1:]==['freeze']:freeze()
    check()
