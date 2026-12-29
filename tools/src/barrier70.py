"""Exact segment of simultaneous Z and Y continuations. No numerical packages needed."""
from middle70 import make,F,folder,p,rk,sha256,json,gzip,sys
from itertools import permutations
tags=('00/','01/','10/','11/','20/','21/')
hashes=('cf12f5a00804c851d2ad2d17232b6663209ca610fe090ad29717dc0727a8e000',
        '02f34063fa1725e13c7140ee0255d4deb2014e3a6712e75f2e28895cb54b35b4')
def values():
    ans=[]
    for i,h in enumerate(hashes,4):
        d=(folder/f'plain{i}.gz').read_bytes()
        assert sha256(d).hexdigest()==h
        ans.append(list(map(F,json.loads(gzip.decompress(d)))))
    return ans
def common(s,t):
    assert len(s)==len(t)
    assert any(all([v[i]for i in order]==sorted(v)for v in (s,t))for order in permutations(range(len(s))))
def joint(m,points):
    assert len(points)==2 and len(m.names)==406 and len(m.rows)==3351 and len(m.groups)==280
    assert len(set(m.names))==406
    assert all(len(x)==406 and x[0]==1 and 0<=min(x)<=max(x)<100 for x in points)
    def pair(row):return tuple(sum(c*x[k] for k,c in row.items())for x in points)
    assert all(min(pair(r))>=0 for r in m.rows)
    assert m.tags.count('denyH')==1
    tilt=0;strict=0
    for key,parts in zip(m.tags,m.groups,strict=True):
        if key=='denyH':continue
        if key.endswith('tilt'):
            assert len(parts)==3
            parts=parts[:2]
            tilt+=1
        good=key in ('width','two bounds','pairU','skip')or key.endswith('/cm')
        strict+=good
        def ok(part):
            return all(min(pair(r))>0 if good else min(pair(r))>=0 for r in part)
        assert any(map(ok,parts)),key
    assert tilt==42
    both=[dict(zip(m.names,x,strict=True))for x in points]
    contours=[]
    for i,x in enumerate(points):
        H,a,b,c,g,q,y=x[:7]
        assert F('.135')*H<a<F('.145')*H and g<F('.17')*H
        assert a==b and c-b==a/200000 and g>F('1.054')*a
        D=g/a-1;Q=q/a
        contours.append((D,Q))
        assert Q+F('1.15')*D>F('1.467760701')
        if i==0:
            assert F('.057234349673')<D<F('.057234349674')
            assert F('1.401941198920')<Q<F('1.401941198921')
        else:
            assert F('.057743286746')<D<F('.057743286747')
            assert F('1.401356053809')<Q<F('1.401356053810')
            assert Q+F('2.72')*D>F('1.5584177937')
        assert Q>F('1.40193')-F('.021')/200000-F('2.72')*max(0,D-F('.057469'))
        print('endpoint',i,'D, Q, Q+1.15D',float(D),float(Q),float(Q+F('1.15')*D))
    def zjobs(v,t):
        i,j=map(int,t[:2]);pre=t[0]+'/'
        a=[v['aU'],v['cU'],v['gU']]
        old=a.pop(i)
        h=v['H'];r=v['y']+old
        assert max(h,r)<p.gamma*min(h,r)
        assert v[pre+'E']==v[pre+'F']==0
        jobs=[h-v['bU'],v['y'],v[pre+'z'],v[t+'x4']]
        ht=[h,r,a[j]+jobs[2],a[1-j]+jobs[3]]
        V,J,S,T=[v[t+n]for n in 'VJSW']
        assert sorted(ht)==[V,J,S,T]
        assert min(jobs)==v[t+'z0'] and sum(sorted(jobs)[:2])==v[t+'z01']
        assert min(jobs)>0
        u=t+'live/'
        assert T>F('.29755')*(J+v[u+'y1'])
        assert J-V+p.W[1]*(S-J)+p.W[2]*(T-S)<p.r*V
        assert all(p.value(c,(V,J,S,T))>v['QU']+v[t+('z01'if mu else 'z0')]for mu,c in zip(p.kinds,p.caps,strict=True))
        delta=2*(J+v[u+'y1'])-2*v[u+'y21']-V-S
        assert delta!=0
        winner='10/'if delta>0 else '12/'
        assert all(v[t+k]==v[u+winner+d]for k,d in zip('abcgQC','abcdQC',strict=True))
        return jobs,ht,winner
    def yjobs(v,t,i,j):
        u=t+'live/'
        name=u+str(i)+str(j)+'/'
        jobs=[v[u+'y1'],v[u+'y2'+str(i)],v[name+'y3']]
        H=[v[t+'VJS'[k]]+y for k,y in zip((i,j,3-i-j),jobs,strict=True)]
        assert min(jobs)>0
        assert sorted(H)==[v[name+n]for n in 'abc'] and H[2]<=v[name+'b']
        assert min(jobs)==v[name+'Y'] and sum(sorted(jobs)[:2])==v[name+'Q']
        return jobs,H
    winners=[]
    for t in tags:
        left,right=[zjobs(v,t)for v in both]
        assert left[2]==right[2]
        winners.append(left[2])
        common(left[0],right[0]);common(left[1],right[1])
        for i,j in permutations(range(3),2):
            left,right=[yjobs(v,t,i,j)for v in both]
            common(left[0],right[0]);common(left[1],right[1])
    print('common choices',len(m.groups)-1,'ordinary events',tilt,'strict groups',strict)
    print('all 6 Z and 36 Y assignments, actual Y',winners)
    (D0,Q0),(D1,Q1)=contours
    assert D0<D1 and Q0>Q1
    print('line slope',float((Q1-Q0)/(D1-D0)))
    return contours
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    joint(make(tags),values())
