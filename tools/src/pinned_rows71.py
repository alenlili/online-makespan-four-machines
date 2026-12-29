"""Link the true farthest Y branch with one of the six alternatives."""
from direct_rows71 import insert
def pin(z,tag,sy,a,p):
    cols=insert(z,tag,sy,a,p,('rank',))
    def actual(name):return p.at(z,tag+name)
    def alt(name):return cols[sy.names.index(name)]
    v,j,s,x,b,c,g,M,Q=[actual(k)for k in ('V','J','S','a','b','c','g','C','Q')]
    t,y=alt('y1'),alt('y21')
    H=j+t
    z.ge(H-x,c-H,s+y-x,c-v-y,t+y-Q)
    # If either Y2 continuation fails the online procedure takes it immediately.
    # Otherwise the actual branch may use the normalized-height witness itself.
    choices=[]
    for other,sign,origin in [('10/',1,v),('12/',-1,s)]:
        branch=[sign*(2*H-v-s-2*y),origin+y-x,c-origin-y]
        for k,true in [('a',x),('b',b),('d',g),('C',M)]:
            row=alt(other+k)-true
            branch.extend([row,-row])
        branch.extend([c-alt(other+'c'),Q-alt(other+'Q')])
        choices.append(branch)
        if sign==1:choices.append([v-s]+branch[1:])
    z.group(tag+'actual_y2',choices)

def couple(z,mode,sy,a,p):
    pin(z,'01/',sy,a,p)
    return z
