"""Exact projection of two distinct boxes and the farther second decision."""
from typing import NamedTuple
from fractions import Fraction as F
from farther import jobs,max_second


class Envelope(NamedTuple):
    offset:F
    machine_limit:F
    last_box_rank:int


class Window(NamedTuple):
    q:F
    v:F
    j:F
    s:F
    t:F
    a:F
    c:F
    g:F
    pair:F
    x:F
    z:F
    old_pair:F


def envelope(data):
    q,v,j,s,t,a,c,g,P,x,z,w=map(F,data)
    if not (F(1,3)<q<1 and 0<=v<=j<=s<=t<a<=c<=g and 0<x<=z and w>=0):
        raise ValueError('unsupported load or parameter order')
    best=None
    for k,(r,u) in enumerate(((x,z),(z,x))):
        cap=min((a+g-t)/(1+q),(a-r)/q)
        max_offset=max_second(s-v,j-v,c-a,P-2*a+j+s,cap-a+s-w-u)
        if max_offset is None:continue
        offs=min(max_offset,(3-q)*cap-a-c-t)
        if offs>=0 and (best is None or offs>best.offset):
            best=Envelope(offs,cap,k)
    return best


def realize(data,B):
    """Return four task sizes and the chosen two-box allowance, or None."""
    B=F(B)
    result=envelope(data)
    if result is None or not 0<=B<=result.offset:return None
    q,v,j,s,t,a,c,g,P,x,z,w=map(F,data)
    k=result.last_box_rank
    M=result.machine_limit
    y=jobs(v,j,s,a,a+B,c,P,M-w-(x if k else z))
    assert y is not None
    L=(1+q)*M-a
    assert L>0
    return (*y,L),M,k
