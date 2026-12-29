"""Checks specific to the integrated R=1.73284071 online algorithm."""
import online8407100 as o
from fractions import Fraction as F
from itertools import product
from collections import Counter
import sys
sys.path.append(str(o.project/'delivery'))
import seam_input as lower
def check_general():
    D=100000000
    p=73284071
    assert o.bound==F(D+p,D)
    for t in (p-1,p,p+1):
        seq=[D-t]*4+[t]*4
        a=o.Scheduler();b=o.Scheduler()
        log=[]
        for v in seq:
            i=a.push(v)
            assert i==b.push(F(7,13)*v)and a.branch==b.branch
            log.append((i,a.branch))
        assert o.rules.opt4(seq)==D and max(a.loads)==(D+t if t<=p else D)
        print('threshold',t,log[-4:],max(a.loads))
    data=lower.file.read_bytes()
    assert lower.sha256(data).hexdigest()==lower.digest
    T=lower.json.loads(lower.gzip.decompress(data))[1]
    n=0;alg=o.Scheduler()
    jobs=[]
    while n>=0:
        t,w,L,s=T[str(n)]
        assert sorted(L)==sorted(alg.loads)
        before=alg.loads.copy()
        i=alg.push(t)
        jobs.append(t)
        n=s[L.index(before[i])]
    load=[sum(v for k,v in zip(w,jobs,strict=True)if k==g)for g in '0123']
    assert lower.target*max(load)<=max(alg.loads)<=o.bound*max(load)
    print('mk55e',len(jobs),max(alg.loads),max(load))
    for change in (-1,0,1):
        mm=1000000
        H=7150000
        short=F(43,25)*mm-(2*mm-o.bound*mm)
        assert o.table.select(False,H,mm,mm,mm,mm,short+change)==('o3' if change<0 else 'roof')
    print('three roof boundaries')
def branches():
    H=F(100000000)
    for key,m,dd,dg,q in [
            ('roof',14000000,'0','.02','1.5'),('o0',13500000,'0','.02','1.4'),
            ('o1',14500000,'0','.02','1.4'),('o3',14000000,'.000004','.02','1.4'),
            ('o4',14000000,'.001281','.02','1.4'),('near_low',14000000,'.000005','.04','1.4'),
            ('low',14000000,'.00004','.054','1.4'),('high',14000000,'.00003','.0541','1.4')]:
        m=F(m)
        c=m*(1+F(dd));g=m*(1+F(dg));q=m*F(q)
        v=(m,m,c,g)
        y=H-m-F('.0011')*H
        switched=o.rk.switch(v,H-c)
        assert switched==(key in ('near_low','low','high'))
        assert o.table.select(switched,H,m,m,c,g,q)==key
        low=(m,c if switched else m,g)
        valid=[o.possible(H,low,y,k)for k in range(3)]
        assert all(valid),(key,valid)
        z,proof=o.table.decision(key)
        obs=dict(zip(z.names[:7],(H,m,m,c,g,q,y),strict=True))
        split=lambda name:int(name[0]=='2')
        side,sub=o.decide(z,proof,obs,split)
        assert side in (0,1) and sub is not None
        if key in ('o1','o0','roof'):
            assert o.restrict(z,proof,obs,split)[0]==side
        results=[]
        for k in [F(1),F(11,17)]:
            vals=tuple(x*k for x in v)
            if switched:j,note=o.switched_second(H*k,vals,g*k,q*k,y*k)
            else:j,note=o.Scheduler().zsecond(H*k,vals,g*k,q*k,(H-c)*k,y*k)
            assert j in (0,2)
            J=y+low[j]
            a,b=[u for i,u in enumerate(low)if i!=j]
            replies=[]
            for inc in [0,100]:
                for val in (H-m-1000,H-m+20000):
                    choice=o.Scheduler().zthird(H*k,J*k,note,a*k,b*k,min(H,J)*k,(max(H,J)+inc)*k,val*k)
                    assert choice in (0,1)
                    replies.append(choice)
            results.append((j,replies))
        assert results[0]==results[1]
        print('case',key,side,results[0],flush=True)
def ycases():
    # Use a positive observation with actual first and second in the common window.
    arr=[F(1)]*4
    top=list(map(F,['.85','.84','.8','.8','.1','.1','.058','.058']))
    j,m=o.projected(arr,F('2.34'),top)
    assert j==1 and isinstance(m,o.coupled.Window)
    assert o.ysecond(m,F('2.34'))==0
    print('coupled interval equality',j)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    import sys
    for code in sys.argv[1:]or ('general','z','y'):
        {'general':check_general,'z':branches,'y':ycases}[code]()
