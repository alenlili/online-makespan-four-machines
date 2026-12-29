"""Compute exact common supports at the retuned .73284070 target."""
from packet70 import parameters,p,folder,json,sha256,sys
import event_full71 as ev
eh=ev.eh
file=folder/'event_full.json'
def generate():
    parameters()
    blocks=eh.corners(p)
    pts=sorted(set().union(*blocks))
    allrows=ev.normals(pts)
    common=set.intersection(*map(set,eh.forms(p)))
    rows=[]
    for r in sorted(allrows-common):
        s=abs(r[-1]) or max(map(abs,r))
        rows.append([-(-k*10**13//s)for k in r])
    assert eh.validate(p,rows)==list(map(len,blocks))
    print('events',list(map(len,blocks)),len(pts),'supports',len(allrows),'extra',len(rows),'positive or zero Q',sum(z[-1]>=0 for z in rows))
    return rows
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    rows=generate()
    if sys.argv[1:]==['create']:
        with file.open('x')as f:json.dump(rows,f,separators=(',',':'))
    assert json.loads(file.read_bytes())==rows
    print(sha256(file.read_bytes()).hexdigest())
