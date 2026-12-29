"""Check b by joining the stored values, without rank70.build or interior70.validate."""
import sys,ctypes,json,gzip,hashlib
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
assert __debug__
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'tools/src'))
from middle70 import make,high,p,folder
import newh70
newh70.enable('b')
def read(n):
    raw=(folder/'peakb'/(n+'.gz')).read_bytes()
    print(n,hashlib.sha256(raw).hexdigest())
    return json.loads(gzip.decompress(raw))
def evalrow(row,v):
    return sum(v[i]*q for i,q in row.items())
def hits(group,v):
    return [i for i,opt in enumerate(group) if all(evalrow(r,v)>=0 for r in opt)]
tags=tuple(i+j+'/' for i in '012' for j in '01')
four=make(tags[:2]+tags[4:])
two=make(tags[2:4])
z=make(tags)
x=list(map(F,read('interior4')))
ix,y=read('interior2')
y=list(map(F,y))
D=dict(zip(four.names,x,strict=True))
E=dict(zip(two.names,y,strict=True))
assert set(D)&set(E)==set(z.names[:7]) and x[:7]==y[:7]
D.update(E)
assert set(D)==set(z.names) and len(z.names)==len(D)==406
v=[D[k]for k in z.names]
assert v[0]==1 and min(v)>=0 and max(v)<100
assert all(evalrow(r,v)>=0 for r in z.rows)
assert all(hits(g,v)for g in z.groups)
basic,_=high()
fix=dict(read('core4_min')[0])
assert basic.names==four.names
assert len(fix)==51 and [k for k,i in fix.items() if i not in hits(basic.groups[k],x)]==[104]
assert fix[104]==2 and basic.tags[104]==four.tags[105]=='01/live/02/rank'
assert basic.groups[104]==four.groups[105] and hits(basic.groups[104],x)==[0]
print('joint',len(z.rows),len(z.groups),'104',hits(basic.groups[104],x))
H,m,b,c,g,Q,y=v[:7]
R=F('1.73284070')
assert p.target==R-1 and m==b
mins={}
def add(k,*rows):
    assert min(rows)>0,(k,min(rows))
    mins.setdefault(k,[]).extend(rows)
for k,G in zip(z.tags,z.groups,strict=True):
    if k in ('earliest','skip','denyH','pairU','width','two bounds') or k.endswith(('/tilt','/cm')):
        score=[[evalrow(h,v)for h in alt]for alt in G]
        j=max(range(len(G)),key=lambda i:min(score[i]))
        add('event' if k.endswith('/tilt') else 'cm' if k.endswith('/cm') else k,*score[j])
        if k=='earliest':
            assert j==8 and min(score[j])>F('.0000022485')
            print('earliest',j,*map(float,score[j]))
add('U',m-F('.135'),F('.145')-m,F('.17')-g,g-F('1.054')*m,c-b-m/200000,F('.00128')*m-c+b)
for i in range(3):
    pair=[m,c,g];J=pair.pop(i)+y
    add('Z widths',p.gamma-J,p.gamma*J-1)
    assert max(a*min(1,J)-d*abs(1-J)for a,d in p.curves)>pair[1]-pair[0]
for t in tags:
    i,j=map(int,t[:2])
    s=t[0]+'/'
    assert D[s+'E']==D[s+'F']==0
    Z=[1-b,y,D[s+'z'],D[t+'x4']]
    old=[m,c,g]
    A=[b,old.pop(i),old.pop(j),old.pop()]
    hh=[a+l for a,l in zip(A,Z)]
    V,J,S,T=[D[t+k] for k in 'VJSW']
    assert sorted(hh)==[V,J,S,T]
    add('Z4',*(h+Z[-1]-R*T for h in hh[:3]))
    l,n=sorted(Z)[:2]
    assert (l,l+n)==(D[t+'z0'],D[t+'z01'])
    u=t+'live/'
    X=D[u+'y1']
    dist=2*(J+X)-V-S-2*D[u+'y21']
    add('far',abs(dist))
    assert V<S
    win='10' if dist>0 else '12'
    assert all(D[t+k]==D[u+win+'/'+f]for k,f in zip('abcgQC','abcdQC'))
    add('width Y',p.r*V-J+V-p.W[1]*(S-J)-p.W[2]*(T-S),T-F('.29755')*(J+X))
    add('caps',*(p.value(a,(V,J,S,T))-Q-l-w*n for w,a in zip(p.kinds,p.caps)))
    for a0,b0 in permutations(range(3),2):
        key=str(a0)+str(b0)
        r=u+key+'/'
        a,b1,c1,G,M,P,Y=[D[r+k]for k in 'abcdCQY']
        jobs=[X,D[u+'y2'+str(a0)],D[r+'y3']]
        heights=[(V,J,S)[k]+h for k,h in zip((a0,b0,3-a0-b0),jobs)]
        assert sorted(heights)==[a,b1,c1] and heights[2]<=b1
        assert min(jobs)==Y>0 and Y+sorted(jobs)[1]==P
        e=G-T
        assert e==R*M-a
        add('largest',*(e-h for h in jobs))
        gap=4*M-sum(Z)-m-b-c-g-sum(jobs)-e
        assert gap==(4-R)*M-b1-c1-T
        add('actual' if key==win else 'other',gap)
        if key==win:print(t,win,gap/4)
        A1,A2=M-e,M-Y-Q
        add('boxes',min(A1,A2)-l,max(A1,A2)-l,max(A1,A2)-n)
        delta=p.blocks(a,b1,c1,G,P)[-1]
        add('delta',delta-b1+a,F('.002049')*a-delta)
        add('coarse',F('1.0024')*a-c1,G-F('1.055')*a,F('1.0585')*a-G)
print([(k,len(w),float(min(w)))for k,w in mins.items()])
assert sum(map(len,mins.values()))==779
assert min(map(min,mins.values()))==min(mins['actual'])==min(mins['other'])==F(1,10**8)
print('PASS')
