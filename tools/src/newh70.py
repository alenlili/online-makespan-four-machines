"""Change the peak only. Replay .70 X data unchanged and retest affected branches."""
from checkmix70 import table
from rescue70 import parameters,group,recover,monotonic,folder,top,p,F,rk,vc,replay,amend,json,gzip,sha256,sys
from functools import lru_cache
from math import prod
from pathlib import Path
gates=['Y','Y2','C0','C1','C2','C3','area']
keys={'prelim':['final/1/2'],'gates':gates,'mixed':['m%d'%j for j in range(1,8)],'mixed1':['j%d'%j for j in range(1,16)]}
config={'a':('1.401945','.6','.25','2.72','.057534'),'b':('1.401945','.6','.09','2.72','.057534')}
tail_charge={'a':F('.25'),'b':F('.25')}
@lru_cache(None)
def enable(key='a'):
    doc=parameters()
    beta,w,cost,slope,knee=map(F,config[key])
    assert beta-cost/200000>F('1.401941198921')
    assert tail_charge[key]>=cost
    assert beta-tail_charge[key]/200000+slope*knee>F('1.401356053810')+slope*F('.057743286747')
    def more(a,b,c,g,Q):
        z=beta*a+w*(b-a)-cost*(c-a)-Q
        return [F('.00190')*a-c+a,F('1.0585')*a-g,z,z-slope*(g-a-knee*a)-(tail_charge[key]-cost)*(c-a)]
    p.more=more
    return doc
def make(name):
    if name=='gates':
        for k in gates:
            yield k,(p.ymodel(k=='Y2')if k.startswith('Y')else p.capmodel(int(k[-1]))if k.startswith('C')else rk.a.cap())
    else:
        for key,m in group(name):
            if key in keys[name]:yield key,m
def source(name,key):
    doc=enable(key)
    return doc if name=='gates' else table(name)
def directory(key):return top/'tools/tmp'/('peak70'+key)
def run(key,seconds,sets):
    doc=enable(key)
    path=directory(key)
    path.mkdir(exist_ok=True)
    vc.checks(p,'.00190_.0585_'+config[key][0]+'_.05302_'+ '+'.join(config[key][1:]))
    end=monotonic()+seconds
    for name in sets:
        ref=source(name,key)
        for k,m in make(name):
            file=path/(k.replace('/','_')+'.json')
            if file.exists():continue
            try:patch,info,steps=recover(m,ref[k],end)
            except TimeoutError:print('paused',name,k,flush=True);return
            print(name,k,steps,'live'if patch is None else (len(patch),info[0]),flush=True)
            with file.open('x')as f:json.dump([k,patch,info],f,separators=(',',':'))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('assertions required')
    run(sys.argv[1],int(sys.argv[2]),sys.argv[3:]or keys)
