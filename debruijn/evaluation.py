"""Testing/integration lead: exact match, edit distance, ambiguity analysis."""
from collections import Counter

def edit_distance(a, b):
    prev = list(range(len(b) + 1))
    for i, ca in enumerate(a, 1):
        cur = [i]
        for j, cb in enumerate(b, 1):
            cur.append(min(prev[j] + 1, cur[-1] + 1, prev[j - 1] + (ca != cb)))
        prev = cur
    return prev[-1]

def evaluate(assembled, reference):
    return {"exact": assembled == reference,
            "edit_distance": edit_distance(assembled, reference),
            "len_assembled": len(assembled), "len_reference": len(reference)}

def enumerate_assemblies(g, start, max_results=5000, max_steps=300000):
    """All DISTINCT Eulerian traversals (as spelled sequences) by backtracking.
    Parallel edges are interchangeable, so we branch on distinct next NODES only.
    Returns (set_of_sequences, complete) - complete=False if a cap was reached."""
    rem = {n: Counter(vs) for n, vs in g.adj.items()}
    total = len(g.edges)
    results, steps, complete = set(), [0], [True]
    path = [start]

    def rec(node):
        if not complete[0]:
            return
        steps[0] += 1
        if steps[0] > max_steps or len(results) >= max_results:
            complete[0] = False
            return
        if len(path) == total + 1:
            results.add(path[0] + "".join(n[-1] for n in path[1:]))
            return
        for nxt in sorted(w for w, c in rem[node].items() if c > 0):
            rem[node][nxt] -= 1
            path.append(nxt)
            rec(nxt)
            path.pop()
            rem[node][nxt] += 1

    rec(start)
    return results, complete[0]
