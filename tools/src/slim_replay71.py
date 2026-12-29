"""Reconstruct the height-normalized Z tables. No numerical solver is loaded."""
from bend_joint import *
from slim_rows71 import strengthen
from height_rank71 import normalize

def enable_slim():
    old=rank.a.six
    orig=rank.reconstruct
    def slim():
        m=old()
        normalize(m,rank.p)
        return m
    def rebuild(z,trees,stats=None):
        for tag in rank.a.tags if 'outside' in z.tags else rank.sides:
            strengthen(z,tag,rank.p)
        return orig(z,trees,stats)
    rank.a.six=slim
    rank.reconstruct=rebuild
if __name__=='__main__':
    enable_slim()
    run()
