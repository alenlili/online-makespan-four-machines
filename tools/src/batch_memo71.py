"""Archive unfinished search subtrees without expanding or executing saved data."""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict
import json,gzip

def address(model,folder):
    rows,groups=model.enumerate_rows()
    h=sha256()
    def add(value):
        h.update(json.dumps(value,separators=(',',':')).encode())
        h.update(b'\n')
    add(model.names)
    for r in rows:
        add([(i,c.numerator,c.denominator) for i,c in sorted(r.items())])
    add(groups)
    return folder/h.hexdigest()

def encode(memo):
    seen={}
    nodes=[]
    def push(node):
        k=id(node)
        if k in seen:return seen[k]
        tag,items=node
        if tag=='cut':values=[[int(i),int(w)]for i,w in items]
        else:values=[push(child) for child in items]
        seen[k]=idx=len(nodes)
        nodes.append([tag if tag=='cut' else int(tag),values])
        return idx
    lookup=[[int(index),push(t),sorted(map(int,used)),sorted(map(int,blocked))]
           for index,data in memo.items() for t,used,blocked in data]
    return nodes,lookup

def decode(payload):
    out=defaultdict(list)
    nodes=[]
    for k,parts in payload[0]:
        nodes.append([k,parts if k=='cut' else [nodes[int(j)]for j in parts]])
    for i,idx,on,blocked in payload[1]:
        out[i].append((nodes[idx],frozenset(on),frozenset(blocked)))
    return out

def save(memo,path):
    path.mkdir(parents=True,exist_ok=True)
    nodes,lookup=encode(memo)
    k=len(list(path.glob('*.gz')))
    data=json.dumps([nodes,lookup],separators=(',',':')).encode()
    with (path/f'{k:05d}.json.gz').open('xb')as out:out.write(gzip.compress(data,3,mtime=0))
    assert encode(decode([nodes,lookup]))==(nodes,lookup)
    print('cache saved',path.name,len(nodes),len(lookup),flush=True)

def restore(memo,path):
    files=sorted(path.glob('*.gz'))
    if not files:return
    nodes,lookup=json.loads(gzip.decompress(files[-1].read_bytes()))
    memo.update(decode([nodes,lookup]))
    print('cache loaded',path.name,len(nodes),len(lookup),flush=True)
