"""Exact feasibility for three height increments under the farther second decision."""
from fractions import Fraction as F

def max_second(f,j,C,D,U):
    """Largest feasible b-a, or None if not even b=a is feasible."""
    f,j,C,D,U=map(F,(f,j,C,D,U))
    if not (0<=j<=f and min(C,D,U)>=0):return None
    half=f/2
    if C<half:return None
    low=min(C,D-min(j,half),max(C-half,U))
    high=min(C,D) if U>=f-j else min(C,D,U)
    result=max(low,high) if high>half else low
    return result if result>=0 else None

def witness(f,j,B,C,D,U):
    """Return (first, light, heavy, second-rank) in normalized height offsets, or None.

    Arguments are the old gaps S-V and J-V, the second height offset, the
    permitted third height offset, the short-pair and the single-job budgets.
    """
    f,j,B,C,D,U=map(F,(f,j,B,C,D,U))
    if not (0<=j<=f and 0<=B<=C and D>=B and U>=0):return None
    if not f:return F(0),B,B,0
    half=f/2
    M=max(B,half)
    if C<M:return None
    if C>=B+half and D>=B+min(half,j):
        return B+half,B,F(0),0
    if D>=B+min(M,j) and U>=min(B,f):
        return M,F(0),B,0
    cap=min(C,D)
    if U<f-j:cap=min(cap,U)
    if cap>=B and cap>half:
        return F(0),B,(B if B>half else (cap+half)/2),1
    return None

def jobs(v,j,s,a,b,c,pair,single):
    """Construct genuine task lengths for the stated three-move subgame."""
    v,j,s,a,b,c,pair,single=map(F,(v,j,s,a,b,c,pair,single))
    if not (0<=v<=j<=s<a<=b<=c):raise ValueError('invalid loads or height order')
    result=witness(s-v,j-v,b-a,c-a,pair-2*a+j+s,single-a+s)
    if result is None:return None
    x,y,z,k=result
    second,third=(a+z-s,a+y-v) if k else (a+y-v,a+z-s)
    return a+x-j,second,third
