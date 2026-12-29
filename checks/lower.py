"""python -B -S checks/lower.py [delivery/edits_joint.json.gz] [--stream]. No imports from the producer."""
import ctypes, os, sys, json, gzip, hashlib, tempfile, runpy, gc, time
from pathlib import Path
from fractions import Fraction as F
from collections import Counter
from itertools import permutations
from decimal import Decimal, getcontext

if not __debug__: raise RuntimeError("assertions required")
main=Path(__file__).resolve().parents[1]
src=main/'delivery'
base=main/'delivery'/'mk55c.json.gz'
default=src/'edits_joint.json.gz'
stream=main/'tools'/'src'/'stream73.py'
old=F(3519579567575406449,2031106468241763781)
def digest(data): return hashlib.sha256(data).hexdigest()
def unique(pairs):
    d=dict(pairs)
    assert len(d)==len(pairs)
    return d
def read(path,expected):
    data=path.read_bytes()
    print(path.name,digest(data))
    assert not expected or digest(data)==expected
    return json.loads(gzip.decompress(data),object_pairs_hook=unique)
def pack(jobs,word,n):
    assert isinstance(word,str) and set(word)<=set('0123'[:n])
    a=[0]*n
    for p,t in zip(jobs,word,strict=True): a[ord(t)-48]+=p
    return a
def add(a,i,p):
    b=list(a); b[i]+=p
    return b
def plus(p,d):
    assert type(p)==type(d)==int and p+d>0
    return p+d
def audit(path):
    goal,front,tail,early,late=read(path,'c772c881b020cf7a529b253b3e6512d9337a460dada9456b0b22cb3cc4ae036d' if path==default else None)
    price,T,V=read(base,'311aa370e62d7bfed954976f6cacbedc571e748f3dd783423da2169a179fea2f')
    assert F(price)<=old and T.keys().isdisjoint(V)
    baseline='--base' in sys.argv
    if baseline: goal,front,tail,early,late=price,{},{},{},[]
    assert front.keys()<=T.keys() and early.keys()<=T.keys() and tail.keys()<=V.keys()
    changed=set()
    for n,i,b,c,s in late:
        assert type(i)==int and 0<=i<6 and (n,i) not in changed
        changed.add((n,i)); V[n][2][i][3:]=[b,c,s]
    target=F(goal)
    N,D=target.as_integer_ratio()
    assert baseline or target>old
    num,den=5,1
    hits=[]; stops=Counter(); incoming=Counter()
    def score(depth,at,value,cap):
        nonlocal num,den,hits
        stops[depth]+=1
        assert value*D>=cap*N,(at,value,cap)
        if value*den<num*cap: num,den,hits=value,cap,[]
        if value*den==num*cap: hits.append((at,value,cap))
    level={'0':((),(0,)*4,(0,)*4)}
    seen=set(); reorders=0
    for depth in range(1,69):
        nxt={}
        for n,(jobs,prior,loads) in level.items():
            assert n not in seen
            seen.add(n)
            p,w,H,S=T[n]
            assert tuple(sorted(H))==prior and len(S)==4 and all(type(v)==int for v in H)
            # Transport machine labels by old load, breaking ties by label.
            new=[None]*4
            for i,a in zip(sorted(range(4),key=lambda i:(H[i],i)),loads,strict=True): new[i]=a
            assert sorted(new)==sorted(loads)
            t=plus(p,front.get(n,0)); w=early.get(n,w)
            now=jobs+(t,); cap=max(pack(now,w,4))
            T[n]=[t,w,new,S]
            for i,u in enumerate(S):
                assert type(u)==int and u>=-1
                after=add(new,i,t)
                if u==-1:
                    score(depth,(n,i),max(after),cap)
                    continue
                key=str(u); incoming[key]+=1
                pairs=sorted(zip(add(H,i,p),after,range(4)),key=lambda z:(z[0],z[2]))
                state=(now,tuple(z[0] for z in pairs),tuple(z[1] for z in pairs))
                reorders+=tuple(sorted(after))!=state[2]
                assert nxt.setdefault(key,state)==state,(key,'merge')
        level=nxt
        time.sleep(.003)
    assert seen==set(T) and level.keys()==V.keys()
    print('front, tails, early stops, rank changes',len(T),len(V),sum(stops.values()),reorders)
    print('merged nodes, extra arcs',sum(v>1 for v in incoming.values()),sum(incoming.values())-len(incoming))
    moves=4*len(T)
    for batch,(n,(x,Y,W)) in enumerate(V.items()):
        if batch%128==0: time.sleep(.01)
        jobs,_,A=level.pop(n)
        A=sorted(A)
        assert len(jobs)==68 and len(Y)==3 and len(W)==6
        dx,*dy=tail.get(n,[0]*4)
        x=plus(x,dx); Y=[plus(t,d) for t,d in zip(Y,dy,strict=True)]
        # Construct the two explicit packings and solve their strict integer bounds.
        caps=[]; rows=[]
        for o,(r0,e0,z0,b,c,s) in enumerate(W):
            assert type(s)==int and 0<=s<3
            i=o//2; j=[j for j in range(3) if j!=i][o%2]
            k=3-i-j; y=Y[i]; m=min(A[i]+x,A[j]+y)
            r=m-A[k]; assert r>0
            first=jobs+(x,y,r)
            a4=pack(first,b+'012',4)
            label=''.join('1' if t==s else '0' for t in range(3))
            a3=pack(first,c+label,3)
            lo=(N*max(a4[:3])-D*m)//D+1
            hi=(D*m-max(N*a4[3],(N-D)*a3[2])-1)//(N-D)
            e=(lo+hi)//2
            if baseline:
                assert r==r0
                e=e0
            assert hi>=lo and e>0
            z=max(a3[0],a3[1],a3[2]+e)
            if baseline:
                assert z<=z0
                z=z0
            assert z>0 and D*m>(N-D)*z
            rows.append([r,e,z,b,c,s])
            caps.append((max(pack(first+(e,),b+'0123',4)),
                         max(pack(first+(e,z),c+label+'23',4))))
        V[n]=[x,Y,rows]
        # Enumerate every distinct-machine prefix, including rank 3 and all repeats.
        large=sorted(jobs,reverse=True)
        for length in range(5):
            for used in permutations(range(4),length):
                if length==0:
                    moves+=4  # all four children continue
                    continue
                i=min(2,used[0]); y=Y[i]
                if length==1:
                    P=(x,y)
                else:
                    j=used[1]-int(used[1]>used[0])
                    o=2*i+min(j,1)
                    P=(x,y,*rows[o][:length-1])
                cap=(max(sum(large[3:]),*(large[t]+v for t,v in enumerate(P)))
                     if length<=2 else caps[o][length-3])
                online=list(A)
                for machine,p in zip(used,P[:-1],strict=True): online[machine]+=p
                moves+=4
                for machine in range(4):
                    if machine in used or length==4:
                        score(69+length,(n,used,machine),max(add(online,machine,P[-1])),cap)
    assert moves==1846636 and sum(stops.values())==30137+6912*(4+24+72+96)
    least=F(num,den)
    if baseline: assert least==old
    print('moves, stops',moves,sum(stops.values()),dict(sorted(stops.items())))
    print('minimum',least,'ties',len(hits),hits[:20])
    getcontext().prec=38
    for name,v in [('goal',target),('least',least),('gain',least-old),('goal gain',target-old)]:
        print(name,Decimal(v.numerator)/v.denominator)
    return [goal,T,V]

if __name__=='__main__':
    args=[Path(a).resolve() for a in sys.argv[1:] if a not in ('--stream','--base')]
    tree=audit(args[0] if args else default)
    raw=json.dumps(tree,separators=(',',':')).encode()
    del tree
    gc.collect()
    print('raw',len(raw),digest(raw),flush=True)
    if not args and '--base' not in sys.argv:
        assert digest(raw)=='1fcf4ae994f56de560bee43e0cb41ee49865e212e16f90ff219951817cc96889'
        assert raw==gzip.decompress((src/'mk55joint.json.gz').read_bytes())
    if '--stream' in sys.argv:
        print('stream73.py',digest(stream.read_bytes()))
        with tempfile.TemporaryDirectory(dir=Path(__file__).resolve().parent) as tmp:
            file=Path(tmp)/'tree.gz'
            file.write_bytes(gzip.compress(raw,mtime=0))
            del raw
            runpy.run_path(str(stream))['replay'](file)
