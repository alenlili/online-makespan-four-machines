"""Construct exact five-job equality instances and inspect every choice."""
from test_five_shape import vertices,origin,Shape,F,lcm
from five_shape import constants

def check(q,A):
    shape=Shape(A,q)
    assert min(shape.faces())==0 and shape.direct() is None
    res=shape.direct(boundary=True)
    J,w,(x,Y,W)=shape.realize(*res,boundary=True)
    mult=lcm(*(p.denominator for p in J+[x]+Y+[p for row in W for p in row[:3]]))
    def scale(v):
        assert v>0 and (v*mult).denominator==1
        return int(v*mult)
    J=list(map(scale,J));x=scale(x);Y=list(map(scale,Y))
    A=list(map(scale,A))
    W=[[*map(scale,row[:3]),*row[3:]]for row in W]
    B=[0]*4
    for p,b in zip(J,w,strict=True):
        B[int(b)]+=p
        assert max(B)<(1+q)*J[0]
    assert B==A and q*2*J[0]>A[-1]
    assert len(J)<=38
    count=0;limit=F(4);ties=[]
    def end(used,rank,loads,jobs):
        nonlocal count,limit,ties
        k=len(used)
        if k==0:p=x
        else:
            i=min(used[0],2);p=Y[i]
            if k>1:
                j=min([h for h in range(4) if h!=used[0]].index(used[1]),1)
                r,e,z,b,c,s=W[2*i+j]
                p=[r,e,z][k-2]
        now=jobs+[p]
        if k<3:cap=3*A[-1]
        else:
            word=(b+'0123') if k==3 else (c+''.join('1' if u==s else '0'for u in range(3))+'23')
            C=[0]*4
            for z1,h in zip(J+now,word,strict=True):C[int(h)]+=z1
            cap=max(C)
            if k==4:assert cap==z
        for h in range(4):
            count+=1
            M=loads.copy();M[h]+=p
            if h in used or k==4:
                v=F(max(M),cap)
                if v<limit:limit=v;ties=[]
                if v==limit:ties.append((rank+str(h),k+1))
                assert v>=1+q
            else:end(used+[h],rank+str(h),M,now)
    end([],'',A,[])
    assert limit==1+q and count==260
    return len(J),count,len(ties)

def test():
    all_edges=0;tot=0
    for q in (F('.7328'),F('.73284'),F('.733'),F('.7328407285')):
        pts=vertices(q)
        # Interior points of edges between the extreme vertices.
        mids=[tuple((F(x)+y)/2 for x,y in zip(pts[i],pts[j]))for i,j in ((0,3),(1,3),(2,3))]
        for c in [*pts,*mids]:
            s,n,t=check(q,origin(*c))
            tot+=1;all_edges+=n
        print('q',q,'profiles',len(pts)+len(mids),'sharp ratio',1/(1-constants(q)[6]))
    print('integer examples',tot,'edges',all_edges)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    test()
