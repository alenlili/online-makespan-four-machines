"""B61 versus B60 and exact integer continuation for the 68-job history."""
from check6555 import *
from math import floor
QINT=F(1486174706776581487,2027970181457631834)
Q60=F('.73283853991797')
HINT=1487983425547266798
YINT=1486174706776581487

def reduced_three(J):
    # Largest 60 old-or-P tasks just before job 73 include all P, e and J[12:].
    assert max(J[:12])<min(J[12:]) and sum(J[:12])==29480
    assert J[12:16]==[1793934]*4
    total=sum(J[12:])
    q=low;R=1+q;l=1/q-1
    H,Y=heights(q,0,0)
    K=1-(1+R)*l*l/(1-l*l)
    M=(1+R)*l/(1-l*l)
    V=l*Y+a+R*(l*Y+c-B0)-total
    W=l*H+a+R*(l*H+a-B1)-total
    assert M>K>0
    lo=-V/K;hi=(K*V+M*W)/(M*M-K*K)
    slack=sum(J[12:16])
    assert sums(J[16:],lo-slack,hi)=={PSTAR}
    assert (K*(PSTAR+slack)+V)/M<min(J[16:])
    print('B61 ranges',int(lo),ceil(hi),ceil((K*(PSTAR+slack)+V)/M))
    H,_=heights(q,PSTAR,0)
    ks=l*H+a;ke=R*(ks-B1)
    big=sums(J[16:],total-slack-ke,ks)
    assert len(big)==2
    out=set()
    for r in range(5):
        for j in range(5-r):
            u=r*J[12]
            H,_=heights(q,PSTAR,u)
            k=l*H+a
            for v in big:
                s=v+j*J[12]
                if s<k and total-u-s<R*(k-B1):out.add((u,s,total-u-s))
    assert out=={(USTAR,SSTAR-29480,ESTAR)}
    print('B61 survivor',sorted(out))

def integer_upper():
    q=QINT
    assert low<q<root<Q60
    l=1/q-1
    hmax=heights(q,PSTAR,USTAR)[0]
    hmin=(ESTAR/(1+q)+B1-a)/l
    assert ceil(hmax)-1==floor(hmin)+1==HINT
    ymin=(HINT-b-c+PSTAR)/l
    ymax=l*HINT+a+b-USTAR
    assert ymin==YINT and YINT<ymax<YINT+1
    print('integer strict test H forced',HINT,'no integer Y strictly between',YINT,YINT+1)

def witness_int(J,old,small=False):
    if small:
        q=Q60
        H,Y=heights(q,PSTAR,USTAR)
        H=floor(H)-5;Y=floor(Y)-5
    else:q=QINT;H=HINT;Y=YINT
    R=1+q
    t=H-b
    yy=[old[1][0],Y-a,old[1][2]-5000000000]
    W=[]
    for i,j in product(range(3),range(2)):
        M=A.copy();h=M.pop(i);v=M.pop(j)
        m=min(t+h,yy[i]+v)
        r=m-M[0]
        _,_,_,w,z,s=old[2][2*i+j]
        if i==1:z=CWORDS[j]
        if small and i==j==1:z=z[:12]+'2020'+z[16:]
        B=layout(J,w,4)
        P=[t,yy[i],r]
        cap=max(p+v for p,v in zip(P,B[:3]))
        e=ceil(R*cap-m)
        assert m>F('3.12')*d and m<e+a
        assert max(J)+max(P)<3*d and sum(J)-sum(sorted(J)[-3:])<3*d
        W.append((r,e,floor(m/q),w,z,s))
    count=0;score=F(3);stops=0
    def play(path,loads,cur):
        nonlocal count,score,stops
        length=len(cur)
        x=t
        if length:
            i=min(2,path[0]);x=yy[i]
        if length>1:
            j=min(1,[u for u in range(4)if u!=path[0]].index(path[1]))
            r,e,z,w,v,s=W[2*i+j]
            x=[r,e,z][length-2]
        assert type(x)is int and x>0
        jobs=cur+[x]
        if length<3:cap=3*d
        elif length==3:cap=max(layout(J+jobs,w+'0123',4))
        else:
            k=13 if small else 0
            P=J[k:]+jobs
            assert sorted(P)==sorted(J+jobs)[k:]
            word=v[k:]+''.join('1'if g==s else '0' for g in range(3))+'23'
            cap=max(layout(P,word,4))
            assert cap==z and 4*z>=T+sum(jobs)
        for u in range(4):
            count+=1
            B=loads.copy()
            B[u]+=x
            if u in path or length==4:
                stops+=1
                ratio=F(max(B),cap)
                assert ratio>=R
                score=min(score,ratio)
            else:play(path+[u],B,jobs)
    play([],A,[])
    assert (count,stops)==(260,196)
    if not small:assert score==R
    print('B60'if small else 'full integer','answers',count,'stops',stops,'least witnessed',score)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    J,tail=source()
    reduced_three(J)
    integer_upper()
    witness_int(J,tail)
    witness_int(J,tail,True)
