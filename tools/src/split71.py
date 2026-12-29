"""Evaluate a certified disjunction with only the current observations, memoizing shared subproofs."""
from fractions import Fraction as F
from functools import lru_cache
from math import lcm

@lru_cache(64)
def rows(model):
    terms,groups=model.enumerate_rows()
    scale=lcm(*(x.denominator for row in terms for x in row.values()))
    return [[(k,x.numerator*(scale//x.denominator)) for k,x in r.items()]for r in terms],groups

def choose(model,proof,known,side):
    data,groups=rows(model)
    fixed={i:F(known[k])for i,k in enumerate(model.names)if k in known}
    if not fixed[0] or min(fixed.values())<0 or max(fixed.values())>100*fixed[0]:return 0,None
    scale=lcm(*(x.denominator for x in fixed.values()))
    x={i:int(v*scale)for i,v in fixed.items()}
    cap=100*x[0]
    owner={i:side(name)for i,name in enumerate(model.names)if i not in x}
    keys=[]
    for row in data:
        private={owner[i]for i,_ in row if i in owner}
        assert len(private)<=1
        keys.append(next(iter(private),None))
    branch=[]
    for group in groups:
        labels={keys[i]for child in group for i in child}-{None}
        assert len(labels)<=1
        label=next(iter(labels),0)
        branch.append(label)
        for child in group:
            for i in child:keys[i]=label
    def negative(combo):
        co={}
        for i,w in combo:
            for j,k in data[i]:co[j]=co.get(j,0)+w*k
        return sum(v*x[i]if i in x else max(v,0)*cap for i,v in co.items())<0
    cache={}
    def take(node):
        loc=id(node)
        if loc in cache:return cache[loc]
        k,parts=node
        if k=='cut':
            halves=[[],[]]
            for i,w in parts:halves[keys[i]or 0].append((i,w))
            for tag,terms in enumerate(halves):
                if negative(terms):
                    result=tag,('cut',terms)
                    break
            else:raise ValueError('no negative side at the stated observation')
        else:
            u=branch[k]
            group=[]
            for child in parts:
                result=take(child)
                if result[0]!=u:break
                group.append(result[1])
            else:result=u,(k,group)
        cache[loc]=result
        return result
    return take(proof)
