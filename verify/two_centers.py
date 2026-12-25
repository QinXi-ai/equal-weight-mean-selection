"""Secondary equality neighborhood for d=11 and for near-switch rows."""
from rows import *
def pieces(g,regions):
    a,b,c,d=regions
    assert 0<a<b<c<d<g[-1]
    def segment(lo,hi):
        return hull([lo]+[x for x in g if lo<x<hi]+[hi])
    ends=set(segment(F(0),a)[1:]+segment(b,c)+segment(d,g[-1]))
    first=set(segment(a,b))
    second=set(segment(c,d))
    return ends,first,second

def profiles_two(d,g,regions):
    nodes=hull(g)[1:]
    ends,first,second=pieces(g,regions)
    assert nodes[0][0]==nodes[0][1] and any(t==f for t,f in ends)
    # Keep only distinct special-node multisets after removing ordinary nodes.
    ends1=ends-set(nodes)
    assert first.isdisjoint(second)
    for prof in multisets(nodes,d):
        s=set(prof)
        if s&ends or (s&first and s&second):yield prof
    for u in sorted(ends1):
        for rest in multisets(nodes,d-1):
            yield tuple(sorted((u,)+rest))
    for src,dst in [(first,second),(second,first)]:
        for u in sorted(src-set(nodes)-ends):
            for rest in multisets(nodes,d-1):
                if dst.intersection(rest):
                    yield tuple(sorted((u,)+rest))
    for u in sorted(first-set(nodes)):
        for v in sorted(second-set(nodes)):
            for rest in multisets(nodes,d-2):
                yield tuple(sorted((u,v)+rest))
