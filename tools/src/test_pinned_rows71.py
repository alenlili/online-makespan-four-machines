"""Exact construction of common-prefix witnesses, testing each actual Y2 branch."""
from dag_slim71 import *
from pinned_rows71 import pin

def values(sy,data,x,y):
    v,j,s,t,z0,z1,w=data
    origins=(v,j,s)
    out=dict(zip(sy.names[:7],data,strict=True))
    out['y1']=x
    for i in range(3):
        out['y2'+str(i)]=y
        for k in range(3):
            if k==i:continue
            path=str(i)+str(k)+'/'
            r=origins[3-i-k]
            h1=origins[i]+x
            h2=origins[k]+y
            h3=min(r+x,max(h1,h2))
            a,b,c=sorted([h1,h2,h3])
            l,u,_=sorted((x,y,h3-r))
            out.update({path+n:v for n,v in zip(('y3','a','b','c','d','Q','Y','C'),
                (h3-r,a,b,c,F('1.0571')*a,l+u,l,F('3.3878')),strict=True)})
    assert set(out)==set(sy.names)
    return out

def test():
    enable_slim()
    tag='01/'
    sy=rank.a.six()
    z,_,_=model('outside',[])
    first=len(z.rows)
    groups=len(z.groups)
    pin(z,tag,sy,rank.a,rank.p)
    check.zlocal(z,False)
    actions=set()
    for d in range(4):
        for k in (-3,0,2):
            eps=F(1,100000)
            v=1
            j=v+eps*d
            s=v+3*eps*d
            t=s
            ports=(v,j,s,t,F('.8'),F('.8'),F('.116'))
            x=F('2.34')
            y=x+(j-v)-(s-v)/2+eps*k
            data=values(sy,ports,x,y)
            alt='12/' if v<s and v+s+2*y>2*(j+x) else '10/'
            route=2 if alt=='12/' else 1 if v==s and k>0 else 0
            actions.add(route)
            vals={tag+'live/'+k:r for k,r in data.items()if k not in sy.names[:7]}
            vals['QU']=ports[-1]
            vals.update(dict(zip((tag+n for n in ('V','J','S','W','z0','z01')),(*ports[:5],sum(ports[4:6])),strict=True)))
            vals.update({tag+('g'if n=='d'else n):data[alt+n]for n in ('a','b','c','d','C','Q')})
            zvals=[vals.get(name,0)for name in z.names]
            yvals=[data[name]for name in sy.names]
            for m,w,r0,g0 in [(sy,yvals,0,0),(z,zvals,first,groups)]:
                for i,r in enumerate(m.rows[r0:]):assert r.dot(w)>=0,(d,k,i,r,r.dot(w))
                for i,g in enumerate(m.groups[g0:]):
                    assert any(all(r.dot(w)>=0 for r in t)for t in g),(d,k,m.tags[g0+i])
            assert all(r.dot(zvals)>=0 for r in z.groups[-1][route])
            zvals[z.names.index(tag+'Q')]-=1
            assert not any(all(r.dot(zvals)>=0 for r in t)for t in z.groups[-1])
    assert len(actions)==3
    print('witnesses 12, six-route assignments 72, final branch indices',sorted(actions),'false Q rejected 12')
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    test()
