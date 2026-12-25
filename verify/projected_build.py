"""Generate projected laws. Exact replay in projected_laws.py uses no LP."""
from functools import lru_cache
import json
import slot_build as sb
from fast_basis import LinearSystem
from sparse_replay import balanced, fields
from universal import sums_exact
from projected_laws import bernstein, parts_for, exact
import fast_low


@lru_cache(28)
def matrix(n,low,high):
    atoms=tuple(sums_exact(low+(n,)*len(high),n))
    h=low+high
    ij,ext=fields(low,high)
    vals=[[1]*len(atoms)]
    vals.extend([r[i] for r in atoms] for i in range(len(h)-1))
    vals.extend([r[i]*(r[j]-(i==j)) for r in atoms] for i,j in ij if j<len(h)-1)
    for a,i in enumerate(ext):
        for r in vals:r.append(0)
        vals.append([balanced(v[i],h[i]) for v in atoms]+[0]*a+[1])
    return LinearSystem(vals)


def get_coeff(n,args):
    low,high,y=args
    ij,ext=fields(low,high)
    s=len(low)+len(high)
    rhs=[*y[:s],*(y[1+s+i] for i,(j,k) in enumerate(ij) if k<s-1),
         *y[1+s+len(ij):]]
    return matrix(n,low,high).solve(rhs)


def solve(n,b,H,c,y):
    if H==1:
        return fast_low.model(n,c).solve(exact(y))
    for level in (2,6):
        w=sb.model(n,H,c,level).solve(y)
        if w:return json.dumps(w,separators=(',',':'))+'\n'
    vertex=None
    limit=2*n+6 if H<=3 else (15 if H==4 else 11)
    for deg in range(2,limit+1):
        group=[-deg]
        for part in parts_for(H,deg):
            if len(part)==1 and vertex is not None:
                group.append(vertex)
                continue
            a=bernstein(n,b,H,c,y,part)
            sol=a and get_coeff(n,a)
            if not sol:
                if len(part)==1:return None
                break
            group.append(json.loads(sol))
            if len(part)==1:vertex=group[-1]
        else:return json.dumps(group,separators=(',',':'))+'\n'
    return None
