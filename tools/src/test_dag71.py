"""Small negative controls for the semantics of shared proofs. No large packet is replayed."""
from contextlib import redirect_stdout
from copy import deepcopy
from io import StringIO
import dag_slim71 as dag
from ycuts import Row
class Toy:
    names=['H','a','b','c','d','Q','y','00/left','20/right','0/E','0/F','0/z']
    rows=[Row({0:-2,7:1})]
    def enumerate_rows(self):
        return self.rows+[Row({7:-1})for i in range(4)],[[[1],[2]],[[3],[4]]]
def original():
    return [['cut',[[0,1],[3,1]]],['cut',[[0,1],[4,1]]],[1,[0,1]],[0,[2,2]]]
def test():
    old=dag.model
    dag.model=lambda mode,b:(Toy(),[],0)
    def validate(nodes):
        with redirect_stdout(StringIO()):
            return dag.verify('outside',[[],nodes])
    try:
        trial=original()
        assert validate(trial)[:5]==[0,0,4,2,4]
        rejected=0
        for k in range(10):
            t=deepcopy(trial)
            if k==0:t[3][1].pop()
            if k==1:t[2][1][0]=2
            if k==2:t[3][0]=1
            if k==3:t[2][1][1]=0
            if k==4:t[0][1][0][1]=-1
            if k==5:t[1][1][1][1]=0
            if k==6:t[0][1].pop()
            if k==7:t[3][1][0]=5
            if k==8:t[1][1][1][0]=8
            if k==9:t[1][1][0][1]=True
            try:validate(t)
            except (AssertionError,ValueError):rejected+=1
            else:raise AssertionError('not rejected '+str(k))
        print('shared node, leaves 2/4, malformed proofs rejected',rejected)
    finally:dag.model=old

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    test()
