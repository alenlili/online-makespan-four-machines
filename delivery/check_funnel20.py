"""Uniform capacity obstruction for two adaptive rounds and a near-balanced endpoint."""
from fractions import Fraction as F

g=1242128470948892
u=2944488436457953
w=3219600828630835
Z=[25450070346703886,25419268018952230,25691349273700590,25691349273700590]
Y=[70187213296232275,70321669992203990]
cases=[(70548389525863095,75931732981986529),(70553954542326885,75935986440944416)]
e=10**10
q=F('.73283')
R=1+q

def check():
    left=g-e;right=g+2*e
    K=(right+u+w+2*e)/R
    H=left+w-e-2*e-K
    L=(K-u+e-left+18*e)/(2*q-1)
    # At W4 the old maximum is too small, then at U4 and at V4.
    assert right<R*left
    assert right+u+e<R*(w-e)
    assert w-e>u+e
    assert K<2*(u-e)
    assert K<u-e+2*(q*left-4*e)
    assert H>0 and q*H>2*e
    assert H>(1-q)*((1-q)*(g+e)+5*e)+8*e
    Vmin=int(q*H-8*e)
    Wmin=int(left-L-2*e)
    assert min(Vmin,Wmin)>0
    print('old lengths at least',Vmin,Wmin,'at q',q,'radius',e)
    for y3,y4 in cases:
        assert right+w+e+max(Z)+e+max(Y+[y3])+e<R*(y4-e)
        cap=int((right+u+max(Z)+Y[0]+y4+4*e)/R)
        jobs=sorted([Vmin]*4+[Wmin]*4+[u-e]*3+[w-e]+
                    [p-e for p in Z+Y+[y3,y4]],reverse=True)
        assert len(jobs)==20 and jobs[-4:]==[Vmin]*4
        B={(0,0,0,0)};sizes=[]
        for p in jobs:
            B={tuple(sorted([v+p*(i==j)for i,v in enumerate(row)]))
               for row in B for j in range(4)if row[j]+p<=cap}
            sizes.append(len(B))
        assert not B
        print('Y3',y3,'capacity',cap,'states',sizes)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    check()
