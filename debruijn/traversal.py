"""Traversal developer: Hierholzer, edge-use verification, sequence spelling."""
import random
from collections import Counter
from .graph import DeBruijnGraph
from .eulerian import check_eulerian

def hierholzer(g, start, shuffle=False, rng=None, trace=None):
    """Iterative Hierholzer. Each pop from adj[v] consumes exactly ONE edge (so parallel
    edges are consumed one at a time). Returns the node path. trace (list) records steps."""
    adj = {n: list(v) for n, v in g.adj.items()}
    if shuffle:
        r = rng or random
        for v in adj.values():
            r.shuffle(v)
    stack, path = [start], []
    while stack:
        v = stack[-1]
        if adj[v]:
            w = adj[v].pop()
            stack.append(w)
            if trace is not None:
                trace.append(f"walk  {v} -> {w}      stack={stack}")
        else:
            stack.pop()
            path.append(v)
            if trace is not None:
                trace.append(f"stuck at {v}: move to path   path(reversed)={path}")
    path.reverse()
    return path

def verify_all_edges_used(g, path):
    """Multiset equality of consecutive node pairs and graph edges."""
    return Counter(zip(path, path[1:])) == g.edge_multiplicity()

def spell(path):
    """First node + last character of every following node."""
    return path[0] + "".join(n[-1] for n in path[1:])

def assemble(kmers, trace=None):
    """Full pipeline. Raises ValueError for graphs with no Eulerian traversal."""
    g = DeBruijnGraph(kmers)
    chk = check_eulerian(g)
    if not chk.ok:
        raise ValueError(f"No Eulerian traversal: {chk.reason}")
    path = hierholzer(g, chk.start, trace=trace)
    if not verify_all_edges_used(g, path):
        raise RuntimeError("internal error: not every edge was used exactly once")
    return g, chk, path, spell(path)
