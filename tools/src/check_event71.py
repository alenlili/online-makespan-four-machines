"""Check every common event inequality against the actual Y and Z rows."""
import event_hull71 as eh, event_full71 as ef, route_hull71 as rh
import ordinary71 as o
from hashlib import sha256
from fractions import Fraction as F
def audit(m,tags,end):
    p=o.rank.p
    n=0
    def pack(r):
        return tuple(sorted((j,z)for j,z in r.items() if z))
    for tag in tags:
        loc={m.names.index(tag+i):j for j,i in enumerate(('a','b','c',end,'Q'))}
        alts=m.groups[m.tags.index(tag+'tilt')]
        assert len(alts)==3
        for rows,required in zip(alts,eh.forms(p),strict=True):
            got=set()
            for r in m.rows+rows:
                if not r or any(i not in loc for i in r):continue
                vec=[0]*5
                for i,w in r.items():vec[loc[i]]=w
                got.add(eh.primitive(vec))
            assert not set(required)-got,(tag,rows,set(required)-got)
            n+=1
    old=m.rows[:]
    total=ef.attach(m,p,tags,end)
    assert total==len(tags)*len(ef.get(p))
    for tag in tags:
        for face in ef.get(p):
            k={m.names.index(tag+i):F(w,10**13)for i,w in zip(('a','b','c',end,'Q'),face)}
            assert any(pack(r)==pack(k)for r in m.rows[len(old):])
    return n,total

def check():
    o.enable_slim()
    p=o.rank.p
    print('Y',audit(o.rank.a.six(),[t+'/'for t in rh.read()],'d'))
    for key in ('o3_none','o4_none','high','near_high'):
        z=o.packet(key)if key.startswith('o') else o.model(key,[])[0]
        print(key,audit(z,o.rank.a.tags if key.startswith('o') else o.rank.sides,'g'))
    rows=ef.get(p)
    for row in rows:
        z=row.copy()
        z[0]-=100
        try:eh.validate(p,[z])
        except AssertionError:continue
        raise AssertionError('accepted damaged row')
    print('rejected',len(rows),'damaged rows, digest',sha256(ef.file.read_bytes()).hexdigest())
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    check()
