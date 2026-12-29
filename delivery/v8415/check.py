"""Replay each branch in exact arithmetic. Run in the stand-alone directory."""
from pathlib import Path
import json
from fractions import Fraction as F
import bridge840,highest,proof8415,check_z840,scalars840
from ycuts import Row
from itertools import product

def verify(model,doc):
    rows,groups=model.enumerate_rows()
    n=len(model.names)
    assert n==len(set(model.names)) and all(groups)
    for row in rows:
        assert all(type(i)==int and 0<=i<n and type(c) in (F,int) for i,c in row.items())
    count=0
    least=None
    def visit(node,allowed,unseen):
        nonlocal count,least
        label,items=node
        if label=='cut':
            acc={}
            assert items
            for i,w in items:
                assert type(i)==int and i in allowed and type(w)==int and w>0
                for k,c in rows[i].items():acc[k]=acc.get(k,0)+w*c
            margin=-acc.get(0,0)-100*sum(max(0,c) for k,c in acc.items() if k)
            assert margin>0
            count+=1
            if least is None or margin<least:least=margin
        else:
            assert type(label)==int and label in unseen
            for part,child in zip(groups[label],items,strict=True):
                visit(child,allowed.union(part),unseen-{label})
    visit(doc,set(range(len(model.rows))),set(range(len(groups))))
    assert count>0
    return count,F(least,10**15)

def local(model,known,side):
    rows,groups=model.enumerate_rows()
    assert known<=set(model.names)
    who=[]
    for row in rows:
        indices={side(model.names[k]) for k in row if model.names[k] not in known}
        assert len(indices)<=1 and indices<={0,1}
        who.append(indices)
    for group in groups:
        assert len(set().union(*(who[k] for block in group for k in block)))<=1

def partitions(name,key,m):
    if name=='bridge840' and key.endswith('/joint'):
        local(m,set(m.names[:10])|{'C','D'},lambda n:int(n.startswith('second/')))
    elif name=='highest' or name=='shift8415' and '/' in key or name=='bridge840' and key.startswith('C/'):
        j=2 if '/base/' in key or key.startswith('C/') else int(key[-1])
        left,right=highest.SUBTREES[j]
        local(m,set(m.names[:7])|{'x'+left[:2],'extra'+left[:2]},
              lambda n:int(n=='x'+right[:3] or right in n))
    elif name=='shift8415' and key=='Y':
        local(m,set(m.names[:5]),lambda n:int(n.startswith('2') or n=='y22'))
        local(m,set(m.names[:7]),lambda n:int(n[:2] in ('12','21')))
    elif name=='shift8415' and key=='Z':
        local(m,set(m.names[:7])|{'1/E','1/F','1/z'},lambda n:int(n.startswith('11/')))

def check():
    if not __debug__:raise RuntimeError('enable assertions')
    scalars840.run()
    check_z840.scalars()
    z=proof8415
    assert F('.73284')<z.target<F('.733')
    assert 4*z.target>F('3.12')*(9-11*z.target)>0 and 3>z.target*(1+z.target)
    assert z.r<F('.007862') and 0<z.spread()<F('.01175')
    assert all(min(A,C)>0 for A,C in z.curves)
    assert z.W==(1,F('2.18'),F('2.29'))
    print('R',1+z.target,'r',z.r,'spread',z.spread(),flush=True)
    count=0
    for name,ms,expected in [
        ('bridge840',bridge840.cert_models,30),
        ('highest',highest.models,104),
        ('zfinal840',check_z840.systems,32),
        ('shift8415',z.models,50)]:
        bag=json.loads((Path(__file__).parent/'docs'/(name+'.json')).read_bytes())
        sizes=[];gaps=[]
        for key,m in ms():
            proof=bag.pop(key)
            size,gap=verify(m,proof)
            partitions(name,key,m)
            sizes.append(size);gaps.append(gap)
        assert len(sizes)==expected and not bag
        count+=sum(sizes)
        print(name,len(sizes),'systems',sum(sizes),'leaves','minimum',min(gaps),flush=True)
    print('PASS',count,'leaves and 18 preliminary combinations')
if __name__=='__main__':check()
