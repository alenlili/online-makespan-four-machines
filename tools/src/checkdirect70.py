"""Replay the three direct 70 packets with recomputed support heights."""
from table70 import *
modes=('roof','o0','o1')
def replay(mode):
    assert mode in modes
    file=folder/(mode+'.gz')
    raw=file.read_bytes()
    digest,expect=json.loads(file.with_suffix('.verified').read_bytes())
    assert sha256(raw).hexdigest()==digest
    trees,nodes=json.loads(gzip.decompress(raw))
    assert not trees
    result=audit(mode,trees,nodes)
    assert result==expect
    print(mode,digest,flush=True)
    return result
if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    data=[replay(key)for key in (sys.argv[1:] or modes)]
    print('nodes, distinct cuts, expanded leaves',*[sum(d[i]for d in data)for i in [2,3,4]])
