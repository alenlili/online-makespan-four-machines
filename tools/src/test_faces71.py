"""Integer checks of shared inequalities, including interior points and sign corruption."""
import route_hull71 as rh
import event_hull71 as eh
from ordinary71 import enable_slim,rank,packet
from random import Random
from itertools import permutations
import json,sys
from hashlib import sha256
def rejected(fn):
    try:fn()
    except AssertionError:return
    raise AssertionError('accepted false support')
def check():
    p=rank.p
    faces=rh.read()
    rnd=Random(71)
    total=negative=0
    for tag,f in faces.items():
        i,j=map(int,tag)
        for order in permutations(range(3)):
            if order[-1]==2:continue
            for z in range(63):
                b,t,r,s=(rnd.randrange(7)for _ in range(4))
                pos=[0,r,r+s]
                heights=[[0,b,b+t][k]for k in order]
                lengths=sorted(h-pos[k]for h,k in zip(heights,(i,j,3-i-j)))
                v=[b,t,r,s,*heights[:2],lengths[0],sum(lengths[:2])]
                assert all(rh.dot(q,v)>=0 for q in f)
                total+=1
        rejected(lambda:rh.verify({**faces,tag:[[-1,0,0,0,0,0,0,0]]}))
        negative+=1
    joint=eh.get(p)
    rejected(lambda:eh.validate(p,[[0,0,0,0,-1]]))
    for c in eh.corners(p):
        for w in c:assert w[0]>0
    m=rank.a.six()
    z=packet('o3_none')
    print('exact vertices',list(map(len,eh.corners(p))),'common rows',len(joint))
    print('route rays',*[len(rh.points(*map(int,t)))for t in sorted(faces)])
    print('route faces',*[len(faces[t])for t in sorted(faces)])
    print('insertion counts',rh.attach(m,p),eh.attach(m,p,faces_tag(faces),'d'),eh.attach(z,p,rank.a.tags,'g'))
    print('interior and tie checks',total,'negative checks',negative+1)
    for archive in (rh.archive,eh.file):
        print('file',archive.name,sha256(archive.read_bytes()).hexdigest())
def faces_tag(faces):return [k+'/'for k in faces]
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    enable_slim()
    check()
