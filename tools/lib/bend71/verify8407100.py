"""Independent reconstruction of all rows and verification of the certificates."""
from paths8407100 import *
import rank8407100 as rk
import sys
from check import verify,local,partitions,scalars840,check_z840,bridge840,highest
base=Path(__file__).resolve().parent.parent

def ylocal(m):
    for j in ("1","2"):
        local(m,set(m.names[:8]),lambda n:int(n.startswith(j) or n=="y2"+j))
    local(m,set(m.names[:10])|{"y21"},lambda n:int(n[:2] in ("02","12","21")))

def checks(p,code):
    config,charge,slope,knee=code.split('+')
    cmax,dmax,q0,dlow,weight=map(F,config.split('_'))
    cost,slope=map(F,(charge,slope))
    r=p.R/4
    assert 0<=weight<=1 and cost>=0 and slope>=0
    assert F('.055')<F(knee)<dmax==F('.0585')
    assert cmax<F('.0024')
    assert 2*p.q-(2-2*r)*F('.055')>q0
    # At delta>=0 the preceding strict comparison gives D>.055.
    # Evaluate the upper endpoint for Q, and separately each affine piece.
    assert F('2')+dmax-F('.282')<F('1.026')*p.R
    assert 1-F('.3004')>F('.699')
    assert F('3.2')*F('.3004')<1 and F('3.23')*F('.3004')<1
    assert F('.675')*F('1.0024')<1-F('.3004')
    assert 1+F('.049')-F('.3004')>1-F('.29625')+F('.002049')
    margins={}
    for C,B in [(0,0),(cmax,0),(cmax,cmax)]:
        for D in (F('.055'),F(knee),dmax):
            Q=q0+weight*B-cost*C-slope*max(0,D-F(knee))
            E=1-p.q+(1-r)*D-r*(B+C)
            gain=Q-2*(1-E)
            u=F('.0020484')-F('.86642')*C-gain
            gaps={'height-min':E-F('.29625'),'height-max':F('.3004')-E,
                  'L-decision':1+(B-Q)/2-F('.29755')*F('1.0024'),
                  'gain':F('.002049')-gain,
                  'envelope0':u+F('.515')*B,'envelope1':u+F('.17')*B+F('.6')*(D-F('.0567978'))}
            for k in (0,2,4,5):
                gaps['F'+str(k)]=p.plane(k,2).dot([1,1+B,1+C,1+D,Q])-p.shift[k][2]
            for key,val in gaps.items():margins[key]=min(margins.get(key,val),val)
    print('high condition',code)
    for key,val in sorted(margins.items()):print(key,str(val),float(val))
    assert min(margins.values())>0
    # Low condition has an explicit E lower bound.
    eta=F('.00080')
    Emax=1-p.q+(1-r)*dlow
    assert Emax<F('.29755')*(1-eta)
    assert F('.0514')-F('.002049')/(2-2*r)>F('.049')
    assert F('.29625')-F('2.5')*eta>F('.294')
    assert p.W[2]<=2*(p.W[1]-1) and 0<=p.W[1]-1<=2
    assert 2*eta<p.r*F('.294')
    # Decreasing C can only relax the two constraints of this event.
    assert 0<2*r<1
    print('low height ceiling',Emax,'weighted gap',2*eta,'upper threshold',p.r*F('.294'))

def comparisons():
    assert len(p.shift)==8 and len(p.extra)==6
    for k in range(2,8):
        for j in range(3):
            assert set(p.plane(k,j))<=set(range(7))
        assert set(p.plane(k,2))=={0,1,3,4} and p.plane(k,2)[4]==-1
        assert p.shift[k]==(0,0,0)
    r=p.R/4
    q=p.q
    assert F('.0020484')/F('.86642')<F('.0024')
    assert 1-q+(1-r)*F('.055')-2*r*F('.0024')>F('.29625')
    assert 1-q+(1-r)*F('.0581')<F('.3001')
    for i,d in enumerate([F('.055'),F('.0581')]):
        plane=p.plane(i,2)
        assert plane[1]<1+2*r
        assert (-1)**i*(plane[3]+2-2*r)>0
        assert plane[0]+plane[1]+(1+d)*plane[3]<2*q-(2-2*r)*d
    assert F('1.053')<1+F('.055')-F('.002049')/(2-2*r)
    assert F('.73284')<p.target
    L,T=(p.plane(i,2) for i in range(2))
    v=-T[3]/(L[3]-T[3])
    assert 0<v<1 and v*L[3]+(1-v)*T[3]==0
    assert v*L[1]+(1-v)*T[1]<1
    u=v*(L[0]+L[1]-p.shift[0][2])+(1-v)*(T[0]+T[1])
    assert 1-u/2>F('.29755')*F('1.0024')
def earlier():
    assert p.q<F(".7328407100")==p.target<F(".733")
    assert 4*p.target>F("3.12")*(9-11*p.target)>0 and 3>p.target*(1+p.target)
    assert p.r<F(".007862") and 0<p.spread()<F(".01175")
    assert all(min(a,c)>0 for a,c in p.curves)
    assert p.W==(1,F("2.18"),F("2.288"))
    assert F(".01175")<F(7,12)*F(".1") and 1/p.gamma-F(".1915")>F(".1915")
    assert F(".8")+F(".1915")*p.gamma<1
    assert p.r*F("2.29")<F(".007862")*p.W[2]
    assert p.W[2]>p.W[1]>2
    assert p.gamma-F(".1")<F(".92")
    assert F(7,6)*F(".1")>F(".116") and 2*F(".1915")*p.gamma<F(".39")
    return True

def earlier_proofs():
    roots=base/"v8415"/"docs"
    count=0
    for name,models in [("bridge840",bridge840.cert_models),("highest",highest.models),("zfinal840",check_z840.systems)]:
        doc=json.loads((roots/(name+".json")).read_bytes())
        here=0
        for key,m in models():
            partitions(name,key,m)
            here+=verify(m,doc.pop(key))[0]
        assert not doc
        print(name,here,flush=True)
        count+=here
    return count


def numeric():
    assert p.target==F("0.7328407100") and p.r==F("0.00709956")
    assert rk.floor==F(".000005") and rk.fence==F(".00004") and rk.roof==F(".00128")
    lower=1-F(".145")*rk.roof
    assert lower>F(".9998")
    assert F(".145")/lower<F(".1451") and F(".17")/lower<F(".1701")
    assert F(".83")*p.R>p.alpha+F(".28")
    assert F(".1451")+p.alpha-1/p.alpha<F(".1915")
    assert 1/p.alpha-F(".1451")>F(".75")
    assert F(".1701")*F(".23469")<F(".0405")
    assert F(".1701")*(p.q+F(".00185"))<p.q-F(".5")
    assert F(".1451")*F("1.0024")<F(".29625")-F(".002049")
    assert F(".145")*F("1.11")<F(".17")

def zlocal(z,alt):
    known=set(z.names[:7])
    local(z,known,lambda n:int(n.startswith("2")))
    for s in (('0','2') if alt else ('0',)):
        local(z,known|{s+'/E',s+'/F',s+'/z'},lambda n:int(n.startswith(s+'1/')))

def check(previous=True):
    if not __debug__:raise RuntimeError("enable assertions")
    comparisons()
    checks(p,'.00190_.0585_1.40193_.05302_.6+.021+2.72+.057469')
    numeric()
    assert earlier()
    if previous:scalars840.run();check_z840.scalars()
    prior=earlier_proofs() if previous else 0
    doc=rk.file('prefix8407100')
    n=0;count=0
    for key,m in p.models():
        if key.startswith("C"):
            initial=set(m.names[:5])|{'common'}
            local(m,initial,lambda n:int(n.startswith("2") or n=="y22"))
            local(m,initial,lambda n:int(n.startswith("1") or n=="y21"))
            shared=initial|{'y20','y22'}|{'y21'}
            local(m,shared,lambda n:int(n[:2] in ("02","12","21")))
        else:partitions("shift8415","Y" if key=="Y2" else key,m)
        n+=verify(m,doc.pop(key))[0];count+=1
    assert count==198
    ylocal(six());ylocal(cap())
    area=verify(cap(),doc.pop('area'))
    assert not doc
    print('prefix',n,'area',area[0],flush=True)
    n+=area[0]
    for nm,items in [('prelim',prelim()),('mixed',(('m'+str(i),front(s))for i,s in enumerate(masks(),1))),
                     ('mixed1',(('j'+str(i),rk.rank_model(rk.subset(i)))for i in range(1,16)))]:
        doc=rk.file(nm+'8407100')
        cnt=0
        for key,sy in items:
            if nm!='prelim':zlocal(sy,nm=='mixed1')
            cnt+=verify(sy,doc.pop(key))[0]
        assert not doc
        print(nm,cnt,flush=True)
        n+=cnt
    size=0;total=0
    for mode in ('outside','low','high','near_low','near_high'):
        stats=[0]
        z,opts,t,seeds=rk.joint(mode,stats)
        for sy,tree,rows in opts:ylocal(sy)
        assert len(opts)==len(seeds)
        zlocal(z,mode!='outside')
        nz,u=verify(z,t)
        print(mode,'Z',nz,float(u),'trees',len(opts),'leaves',stats[0],flush=True)
        n+=nz;size+=len(opts);total+=stats[0]
    print('direct',prior+n,'new',n,'trees',size,'projected',total)
if __name__=='__main__':
    check('--new' not in sys.argv)
