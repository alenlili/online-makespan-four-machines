"""Embed a full common-input Y continuation in a single private Z branch."""
def insert(z,tag,sy,a,p,trim=()):
    fixed=a.shared(z,tag)
    assert tuple(sy.names[:7])==p.fixed
    remap=list(fixed)
    for name in sy.names[7:]:
        key=tag+'live/'+name
        assert key not in z.names
        remap.append(z.v(key))
    def row(r):
        return p.total(v*remap[i]for i,v in r.items())
    z.ge(*(row(r)for r in sy.rows))
    for name,group in zip(sy.tags,sy.groups,strict=True):
        if any(name.endswith(q)for q in trim):continue
        z.group(tag+'live/'+name,[[row(r)for r in t]for t in group])
    v=remap[0]
    for w in remap[7:]:
        z.ge(100*v-w)
    return remap

def select(mode):
    return ('01/',)

def couple(z,mode,sy,a,p):
    for tag in select(mode):
        insert(z,tag,sy,a,p,('rank',))
    return z
