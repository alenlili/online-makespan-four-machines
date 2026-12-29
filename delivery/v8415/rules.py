"""Online rule for four identical machines. No third-party dependency.

The input may consist of positive integers or Fraction values.
All comparison constants are exact. Machine numbers start at 0.
"""
from fractions import Fraction as F

q = F('.73284')
R = 1+q
k = F(23,100)
h = q-F(1,2)
delta = (11-15*q)/4
W = h+delta
tau = 1+delta/q
alpha = F('1.0093714')
theta = F(0)


def steer(a,b,c,d,p,last_c,last_d,pair):
    """Guard used only after the M3 preconditions have been met."""
    return (21*d <= 100*a <= 22*d and 100*min(c-last_c,d-last_d) >= 21*d
            and 1000000*p+254347*a+650823*b <= 689617*d+290266*c
            and 1000000*p+449629*a+377794*b <= 807225*d+152618*c
            and 16657340*c+86627609*(a+p)+33856443*b<=100000000*d+33856443*pair)


def potential(a,b,c,d,p,last_d,big):
    """Necessary conditions for a later threat after using rank 0 here."""
    A = min(d/q,(a+p)/q,b/h)
    if c+d+a+p > (W+2*q)*A:
        return False
    t = q*A-b
    if min(last_d+p,last_d+t,p+t) > A:
        return False
    # Previous large jobs other than the last job on the highest machine.
    older = list(big)
    for job in (p,last_d):
        if job in older:
            older.remove(job)
    older += [0]*8
    Z,Y = older[3],older[6]+older[7]
    if 5*Z < d or 50*(Z+older[7]) < 13*d:
        return True
    G = d+a+p+c
    U1 = (3*A-G)/R-Y-t
    U2 = q*((3-q)*A-G)/(3-q)
    return Z <= U1 and older[2]+Z <= U1+U2


def opt4(big):
    """Exact makespan on at most twelve jobs, largest job first."""
    if not big:
        return 0
    best = sum(big)
    lo = max(big[0], F(sum(big),4))

    def visit(i, loads):
        nonlocal best
        if loads[3] >= best or best == lo:
            return
        if i == len(big):
            best = loads[3]
            return
        for j in range(4):
            if j and loads[j] == loads[j-1]:
                continue
            if loads[j]+big[i] >= best:
                break
            v = list(loads)
            v[j] += big[i]
            visit(i+1, sorted(v))

    visit(0,[0]*4)
    return best


def select(s, p, big, marked, last_d, last_c=0):
    """s sorted ascending. big contains up to twelve largest jobs INCLUDING p.
    marked is the vector of tags (0 empty, 1 M2/N/E/G, 2 JX, 3 K) in the same order as s.
    last_c, last_d are the last jobs on the machines of ranks c and d (zero if empty).
    Returns a rank in s and the rule branch.
    """
    a,b,c,d = s
    T = a+b+c+d+p
    if 10*a >= 9*d and 100*p <= 11*d:
        return 3, 'H'
    if min(a+p,b) > k*T:
        if b+p <= R*max(F(T,4),p) or b+p <= R*opt4(big):
            return 1, 'F'
        return 0, 'F0'
    if 10*b >= 9*d and 100*(a+p) <= 33*d:
        return 3, 'D'
    if (10*c >= 9*d and 100*(b+p) <= 33*d and 3 in marked[2:] and d+p <= R*big[0]):
        return 3, 'D2'
    if 100*max(b,p) <= 34*d:
        return (2 if 100*c <= 34*d else 1), 'S'
    if 10*c >= 9*d:
        if (not marked[2] and not marked[3] and 100*b <= 34*d
                and 10*p > 7*c and 25*p > 68*a
                and (100*b>19*d or 100567*(a+p)>=100000*d)
                and d/alpha+theta*(d-c) <= a+p <= alpha*c):
            pair = sum(big[5:7])
            if steer(a,b,c,d,p,last_c,last_d,pair):
                return 0, 'M0'
            return 1, 'M3'
    elif (28*d <= 100*b <= 31*d and 675*d < 1000*p <= 1100*d and (
          1355000*(b+p-d)+1000000*(2*c-b-d+last_d)>1304*d
          or (b+p>d and 100000*(2*b+p-d)>29965*d))):
        return 1, 'G'
    elif d <= alpha*(a+p) and a+p <= alpha*d:
        if 10*p > 7*d and 25*p > 68*a:
            if (100*c <= 19*d and 5*p > 4*d and c+p > d and 100567*(a+p) >= 100000*d
                    and (100000*(c+p)>100567*d or 100000*(a+p)+51300*(b-a)-16500*(d-last_d-a) >= 99840*d)):
                return 2, 'K'
            for j in (1,2):
                if (100*s[j] <= 34*d and (j==1 or 1000*c<=285*d)
                            and s[j]+p > alpha*d):
                    return j, 'M2'
        elif 100*c <= 34*d:
            if marked[3] == 2:
                if min(d,a+p) >= q*(last_d-b)/(1-q):
                    return 1, 'E'
                return 0, 'E0'
            if d <= tau*(a+p) and potential(a,b,c,d,p,last_d,big):
                return 1, 'N'
    if 100*p > 317*d:
        return 2, 'J3'
    if 5*p > 7*d:
        return 1, 'J2'
    return 0, 'L'
