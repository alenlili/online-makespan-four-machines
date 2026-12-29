"""Reconstruct the combined Z/Y system, with Y1 shared by all six responses."""
from dag_slim71 import *
from direct_rows71 import couple
def enable(mode):
    original=rank.reconstruct
    def joined(z,trees,stats=None):
        couple(z,mode,rank.a.six(),rank.a,rank.p)
        return original(z,trees,stats)
    rank.reconstruct=joined
    enable_slim()

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    mode=sys.argv[1]
    assert mode in modes and sys.argv[2:] in ([],['build'])
    enable(mode)
    execute(mode,bool(sys.argv[2:]),'joined_','_direct5')
