"""Graph theory lead: Eulerian path/circuit conditions."""
from dataclasses import dataclass
from collections import defaultdict

@dataclass
class EulerianCheck:
    kind: str            # 'circuit' | 'path' | 'invalid'
    start: str | None
    end: str | None
    reason: str
    @property
    def ok(self):
        return self.kind != "invalid"

def weakly_connected(g):
    """All edges lie in one weakly connected component."""
    active = [n for n in g.nodes if g.indeg[n] + g.outdeg[n] > 0]
    und = defaultdict(set)
    for u, v, _ in g.edges:
        und[u].add(v); und[v].add(u)
    seen, stack = {active[0]}, [active[0]]
    while stack:
        x = stack.pop()
        for y in und[x]:
            if y not in seen:
                seen.add(y); stack.append(y)
    return len(seen) == len(active)

def check_eulerian(g):
    """Directed multigraph has
       - an Eulerian CIRCUIT iff every node has in==out and edges are connected;
       - an Eulerian PATH iff exactly one node has out-in=+1 (start), exactly one has in-out=+1 (end),
         all others balanced, and edges are connected."""
    starts = [n for n in g.nodes if g.balance(n) == 1]
    ends = [n for n in g.nodes if g.balance(n) == -1]
    big = [n for n in g.nodes if abs(g.balance(n)) > 1]
    if big:
        return EulerianCheck("invalid", None, None, f"|out-in| > 1 at {big}")
    if len(starts) != len(ends) or len(starts) > 1:
        return EulerianCheck("invalid", None, None,
                             f"{len(starts)} start-like and {len(ends)} end-like nodes (need 0/0 or 1/1)")
    if not weakly_connected(g):
        return EulerianCheck("invalid", None, None, "edges are not in one connected component")
    if starts:
        return EulerianCheck("path", starts[0], ends[0], "semi-balanced: one start, one end")
    return EulerianCheck("circuit", g.nodes[0], g.nodes[0], "balanced: Eulerian circuit")
