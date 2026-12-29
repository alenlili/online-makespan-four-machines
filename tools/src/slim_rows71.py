"""Fourth-job closure rows for genuine fallback paths. Plain rational arithmetic."""
from fractions import Fraction as F
def strengthen(z,tag,p):
    P=p.at
    v,j,s,t,x,y,c,Q,K,x0,pair=[P(z,tag+i)for i in ('V','J','S','W','a','b','c','Q','C','z0','z01')]
    q=P(z,'QU')
    f=s-v;h=F(1,2)*f
    B=y-x
    D=Q-2*x+j+s
    C=c-x
    A=x-p.target*K
    L=K-x+s-q
    zz=pair-x0
    z.ge(C-h,D-B)
    for index,cost in enumerate((x0,zz)):
        U=L-cost
        plans=[[C-h-B,D-B-h],[C-h-B,D-B-j+v],
               [U-B,D-B-h],[U-B,D-B-j+v],
               [D-h,U-s+j],[D-h,U-h,U-B]]
        if index:plans.insert(0,[A-zz])
        z.group(tag+'additional',plans)
