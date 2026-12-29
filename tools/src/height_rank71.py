"""Normalize the third Y height, then add affine rows for the sorted job sizes."""
from fractions import Fraction as F
from itertools import permutations
tags=('01/','02/','10/','12/','20/','21/')

def normalize(m,p):
    def val(n):return p.at(m,n)
    origins=[val('W'+str(k))for k in range(1,4)]
    v,j,s=origins
    old,oldgroups=m.enumerate_rows()
    n=len(m.rows)
    keep={}
    for tag in tags:
        x,y=map(int,tag[:2])
        z=3-x-y
        h1=val('y1')+origins[x]
        h2=val('y2'+str(x))+origins[y]
        h3=val(tag+'y3')+origins[z]
        a,b,c,Q,Y=[val(tag+i)for i in ('a','b','c','Q','Y')]
        k=m.tags.index(tag+'rank')
        assert m.groups[k]==[[a-g,b-h] for g,h,_ in permutations((h1,h2,h3))]
        keep[k]=(1,3,4,5)
        m.groups[k]=[m.groups[k][i] for i in keep[k]]
        total=a+b+c-h1-h2-h3
        m.ge(total,-total,b-h3,h1+h2-a-c,b+c-h1-h2,
             a+b+c-v-j-s+Y-2*Q,Y+b-v-Q,Q-Y-b+s,
             a-v-Y,a+b-v-j-Q,b-origins[z]-Y)
    new,newgroups=m.enumerate_rows()
    remap={k:k for k in range(n)}
    for k,(g,t) in enumerate(zip(oldgroups,newgroups,strict=True)):
        for i,choice in zip(keep.get(k,range(len(g))),t,strict=True):
            remap.update(zip(g[i],choice,strict=True))
    assert all(old[i]==new[j]for i,j in remap.items())
    def shrink(tree):
        k,parts=tree
        if k=='cut':
            return [k,[[remap[i],w]for i,w in parts]]
        children=keep.get(k,range(len(parts)))
        return [k,[shrink(parts[i])for i in children]]
    return shrink
