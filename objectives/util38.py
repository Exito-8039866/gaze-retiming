import sys,csv
sys.set_int_max_str_digits(200000)
csv.field_size_limit(25000000)
from common import *
import methods
def build(z):
    return methods.Model(*methods.constraints(z),flatten(z.q),methods.areas(z.t,z.d))
def surface_edges(n,cols):
    assert n%cols==0
    links=[]
    for i in range(n):
        if i%cols:links.append((i-1,i))
        if i>=cols:
            links.append((i-cols,i))
            if i%cols:links.append((i-cols-1,i))
    return links
def graph_hash(m):
    return fp([m.scale,m.l,m.u,m.q,m.edges,m.w])
def identifier(src,i):return '%s_%04d.json.gz'%(src,int(i))
def unionwrite(path,rows,keys=None):
    if rows:keys=list(dict.fromkeys(k for v in rows for k in v))
    write(path,[{k:r.get(k,'') for k in keys} for r in rows],keys)

