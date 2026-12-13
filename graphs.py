# Enumeration for Theorem 8.2 and Proposition 8.3. Theorem 8.5 covers every graph.
#
# A graph is called ordered if its vertices can be listed in such a way
# that the earlier neighbors of every vertex form an initial segment of
# the earlier vertices. The class counted as covered is the smallest class
# containing the ordered graphs and closed under disjoint unions and joins.
#
# The program lists, for every number of vertices up to NMAX, the number
# of graphs up to isomorphism, of ordered graphs, of graphs with no
# induced path on 4 vertices, and of covered graphs. It also checks that
# ordered = complement of an interval graph (via a second, independent
# test: chordal with no asteroidal triple), and it prints the minimal
# graphs outside this class.

import sys
from itertools import combinations, permutations

NMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 7

def pairs(n):
    return list(combinations(range(n), 2))

def adjacency(n, mask, index):
    adj = [set() for _ in range(n)]
    for (i, j), k in index.items():
        if mask >> k & 1:
            adj[i].add(j)
            adj[j].add(i)
    return adj

def classes(n):
    # one representative for each isomorphism class
    pr = pairs(n)
    index = {p: k for k, p in enumerate(pr)}
    maps = []
    for s in permutations(range(n)):
        maps.append([index[tuple(sorted((s[i], s[j])))] for (i, j) in pr])
    seen = bytearray(1 << len(pr))
    reps = []
    for mask in range(1 << len(pr)):
        if seen[mask]:
            continue
        reps.append(mask)
        bits = [k for k in range(len(pr)) if mask >> k & 1]
        for m in maps:
            image = 0
            for k in bits:
                image |= 1 << m[k]
            seen[image] = 1
    return reps, index

def induced(adj, part):
    part = sorted(part)
    pos = {v: i for i, v in enumerate(part)}
    return [set(pos[w] for w in adj[v] if w in pos) for v in part]

def complement(adj):
    n = len(adj)
    return [set(range(n)) - adj[v] - {v} for v in range(n)]

def components(adj):
    n = len(adj)
    left = set(range(n))
    out = []
    while left:
        stack = [left.pop()]
        comp = set(stack)
        while stack:
            v = stack.pop()
            for w in adj[v]:
                if w in left:
                    left.remove(w)
                    comp.add(w)
                    stack.append(w)
        out.append(comp)
    return out

def ordered(adj):
    # is there an order with initial segments of earlier neighbors?
    n = len(adj)
    for s in permutations(range(n)):
        good = True
        for i in range(n):
            flags = [s[j] in adj[s[i]] for j in range(i)]
            if any(flags[j + 1] and not flags[j] for j in range(i - 1)):
                good = False
                break
        if good:
            return True
    return False

def chordal(adj):
    # no induced cycle of length at least 4, by simplicial elimination
    adj = [set(a) for a in adj]
    left = set(range(len(adj)))
    while left:
        for v in left:
            nb = adj[v] & left
            if all(b in adj[a] for a, b in combinations(sorted(nb), 2)):
                left.remove(v)
                break
        else:
            return False
    return True

def asteroidal(adj):
    # 3 vertices, any 2 joined by a path avoiding the neighbors of the third
    n = len(adj)
    def joined(a, b, c):
        banned = adj[c] | {c}
        if a in banned or b in banned:
            return False
        stack, seen = [a], {a}
        while stack:
            v = stack.pop()
            if v == b:
                return True
            for w in adj[v]:
                if w not in seen and w not in banned:
                    seen.add(w)
                    stack.append(w)
        return False
    for a, b, c in combinations(range(n), 3):
        if joined(a, b, c) and joined(a, c, b) and joined(b, c, a):
            return True
    return False

def interval(adj):
    return chordal(adj) and not asteroidal(adj)

def nopath(adj):
    # no induced path on 4 vertices
    n = len(adj)
    for q in permutations(range(n), 4):
        if q[0] < q[3]:
            a, b, c, d = q
            if b in adj[a] and c in adj[b] and d in adj[c] and \
               c not in adj[a] and d not in adj[a] and d not in adj[b]:
                return False
    return True

def covered(adj):
    if len(adj) <= 1 or ordered(adj):
        return True
    for g in (adj, complement(adj)):
        comps = components(g)
        if len(comps) > 1:
            return all(covered(induced(adj, c)) for c in comps)
    return False

def minimal(adj):
    # not covered, with all the graphs obtained by deleting a vertex covered
    n = len(adj)
    return all(covered(induced(adj, set(range(n)) - {v})) for v in range(n))

def edges(adj):
    return " ".join("%d%d" % (v + 1, w + 1) for v in range(len(adj)) for w in sorted(adj[v]) if v < w)

print("vertices  graphs  ordered  no path on 4  covered   minimal outside")
agree = True
found = []
for n in range(1, NMAX + 1):
    reps, index = classes(n)
    count = [0, 0, 0, 0]
    for mask in reps:
        adj = adjacency(n, mask, index)
        o = ordered(adj)
        if o != interval(complement(adj)):
            agree = False
        c = covered(adj)
        count[0] += o
        count[1] += nopath(adj)
        count[2] += c
        if not c and minimal(adj):
            count[3] += 1
            found.append((n, edges(adj)))
    print("%8d  %6d  %7d  %12d  %7d  %19d" % (n, len(reps), count[0], count[1], count[2], count[3]))
print("ordered = complement of an interval graph:", "ok" if agree else "FAILED")
print("minimal graphs outside the closure under disjoint unions and joins, by their edges:")
for n, e in found:
    print("  %d vertices: %s" % (n, e))
