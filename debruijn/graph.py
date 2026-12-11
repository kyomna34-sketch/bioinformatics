"""Graph developer: directed multigraph (node=(k-1)-mer, edge=k-mer), degrees, summary."""
from collections import defaultdict, Counter

class DeBruijnGraph:
    def __init__(self, kmers):
        if not kmers:
            raise ValueError("empty k-mer list")
        if len({len(x) for x in kmers}) != 1:
            raise ValueError("all k-mers must have the same length")
        self.k = len(kmers[0])
        # one entry per k-mer occurrence: duplicates are parallel edges
        self.edges = [(km[:-1], km[1:], km) for km in kmers]
        self.adj = defaultdict(list)
        self.indeg = defaultdict(int)
        self.outdeg = defaultdict(int)
        for u, v, _ in self.edges:
            self.adj[u].append(v)
            self.adj[v]                      # make sure v exists as a key
            self.outdeg[u] += 1
            self.indeg[v] += 1
        self.nodes = sorted(set(self.indeg) | set(self.outdeg))

    def balance(self, n):
        return self.outdeg[n] - self.indeg[n]

    def edge_multiplicity(self):
        return Counter((u, v) for u, v, _ in self.edges)

    def summary(self):
        mult = self.edge_multiplicity()
        return {"k": self.k, "nodes": len(self.nodes), "edges": len(self.edges),
                "distinct_edges": len(mult),
                "parallel_edges_extra": len(self.edges) - len(mult),
                "self_loops": sum(c for (u, v), c in mult.items() if u == v)}

    def degree_report(self):
        rows = [f"{'node':<14}{'in':>4}{'out':>5}{'out-in':>8}"]
        for n in self.nodes:
            rows.append(f"{n:<14}{self.indeg[n]:>4}{self.outdeg[n]:>5}{self.balance(n):>+8d}")
        return "\n".join(rows)

    def adjacency_report(self):
        rows = []
        for n in self.nodes:
            outs = Counter(self.adj[n])
            if outs:
                rows.append(f"{n} -> " + ", ".join(f"{v}" + (f" (x{c})" if c > 1 else "") for v, c in sorted(outs.items())))
        return "\n".join(rows)

    def to_dot(self):
        """Graphviz DOT text (optional visualisation: dot -Tpng graph.dot -o graph.png)."""
        lines = ["digraph G {", "  rankdir=LR;"]
        for (u, v), c in sorted(self.edge_multiplicity().items()):
            lab = u + v[-1]
            lines.append(f'  "{u}" -> "{v}" [label="{lab}' + (f' x{c}' if c > 1 else "") + '"];')
        lines.append("}")
        return "\n".join(lines)
