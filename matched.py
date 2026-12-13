# Finite matched pairs of groups L = K Gamma, with K and Gamma meeting at e.
# Checks the bicrossed product formulas and the coaction on N x Gamma used
# in the paper, with N the functions on L and L acting by left translation.
#
# Conventions:
#   gamma k = a_gamma(k) b_k(gamma),  a_gamma(k) in K,  b_k(gamma) in Gamma
#   M has basis u_gamma d_k, with d_k the Dirac mass at k in K
#   Delta(u_gamma d_m) = sum over kl=m of u_gamma d_k (x) u_{b_k(gamma)} d_l
#   P has basis V_gamma d_x, with x in L
#   delta(V_gamma d_x) = sum over k of u_gamma d_k (x) V_{b_k(gamma)} d_{k^-1 x}
#
# It also counts the 1-dimensional representations, as the dimension of the
# abelianization of the dual algebra, and compares with the number of pairs
# formed by an element of Gamma fixed by K and a character of K.
#
# Usage: python3 matched.py

from fractions import Fraction
from itertools import product


def mul(p, q):
    return tuple(p[i] for i in q)


def inv(p):
    r = [0] * len(p)
    for i, j in enumerate(p):
        r[j] = i
    return tuple(r)


def generate(gens, n):
    e = tuple(range(n))
    seen = {e}
    todo = [e]
    while todo:
        p = todo.pop()
        for g in gens:
            q = mul(p, g)
            if q not in seen:
                seen.add(q)
                todo.append(q)
    return sorted(seen)


def add(x, key, c):
    v = x.get(key, 0) + c
    if v == 0:
        x.pop(key, None)
    else:
        x[key] = v


class Pair:
    def __init__(self, name, n, gensK, gensG):
        self.name = name
        self.e = tuple(range(n))
        self.K = generate(gensK, n)
        self.G = generate(gensG, n)
        self.fact = {}
        for k in self.K:
            for g in self.G:
                self.fact[mul(k, g)] = (k, g)
        self.L = sorted(self.fact)
        assert len(self.L) == len(self.K) * len(self.G), "not a factorization"
        assert self.L == generate(list(gensK) + list(gensG), n), "KG is not a group"
        self.a = {}
        self.b = {}
        for g in self.G:
            for k in self.K:
                self.a[g, k], self.b[k, g] = self.fact[mul(g, k)]

    # the algebra M, basis keys (gamma, k)
    def mulM(self, s, t):
        (g, k), (h, l) = s, t
        return (mul(g, h), l) if self.a[inv(h), k] == l else None

    def starM(self, s):
        g, k = s
        return (inv(g), self.a[g, k])

    def Delta(self, s):
        g, m = s
        return {((g, k), (self.b[k, g], mul(inv(k), m))): 1 for k in self.K}

    def haar(self, s):
        return Fraction(1, len(self.K)) if s[0] == self.e else 0

    # the algebra P, basis keys (gamma, x)
    def mulP(self, s, t):
        (g, x), (h, y) = s, t
        return (mul(g, h), y) if mul(inv(h), x) == y else None

    def starP(self, s):
        g, x = s
        return (inv(g), mul(g, x))

    def lam(self, s):
        g, k = s
        return {(g, mul(k, h)): 1 for h in self.G}

    def delta(self, s):
        g, x = s
        return {((g, k), (self.b[k, g], mul(inv(k), x))): 1 for k in self.K}


def tmul(x, y, muls):
    z = {}
    for s, c in x.items():
        for t, d in y.items():
            key = []
            for m, si, ti in zip(muls, s, t):
                r = m(si, ti)
                if r is None:
                    break
                key.append(r)
            else:
                add(z, tuple(key), c * d)
    return z


def tstar(x, stars):
    return {tuple(f(si) for f, si in zip(stars, s)): c for s, c in x.items()}


def leg(x, i, f):
    # applies the linear map f, from basis keys to tensors, on leg i
    z = {}
    for s, c in x.items():
        for t, d in f(s[i]).items():
            add(z, s[:i] + t + s[i + 1:], c * d)
    return z


def characters(p):
    # number of characters of K, the index of its commutator subgroup
    comm = {mul(mul(x, y), mul(inv(x), inv(y))) for x in p.K for y in p.K}
    return len(p.K) // len(generate(sorted(comm), len(p.e)))


def reduce(basis, v):
    # basis: dict from pivot position to a vector with leading entry 1
    v = list(v)
    for i in range(len(v)):
        if v[i] != 0:
            if i in basis:
                c = v[i]
                v = [x - c * y for x, y in zip(v, basis[i])]
            else:
                c = v[i]
                basis[i] = [x / c for x in v]
                return True
    return False


def onedim(p):
    # dual algebra: basis dual to the u_gamma d_k, with product dual to Delta
    M = [(g, k) for g in p.G for k in p.K]
    idx = {s: i for i, s in enumerate(M)}
    n = len(M)

    def prod(s, t):
        (g, k), (h, l) = s, t
        return idx[g, mul(k, l)] if h == p.b[k, g] else None

    table = [[prod(s, t) for t in M] for s in M]

    def left(i, v):
        w = [Fraction(0)] * n
        for j, c in enumerate(v):
            if c != 0 and table[i][j] is not None:
                w[table[i][j]] += c
        return w

    def right(i, v):
        w = [Fraction(0)] * n
        for j, c in enumerate(v):
            if c != 0 and table[j][i] is not None:
                w[table[j][i]] += c
        return w

    basis = {}
    todo = []
    for i in range(n):
        for j in range(i):
            v = [Fraction(0)] * n
            if table[i][j] is not None:
                v[table[i][j]] += 1
            if table[j][i] is not None:
                v[table[j][i]] -= 1
            if reduce(basis, v):
                todo.append(v)
    while todo:
        v = todo.pop()
        for i in range(n):
            for w in (left(i, v), right(i, v)):
                if reduce(basis, w):
                    todo.append(w)
    return n - len(basis)


def check(p):
    M = [(g, k) for g in p.G for k in p.K]
    P = [(g, x) for g in p.G for x in p.L]
    oneM = {(p.e, k): 1 for k in p.K}
    lam1 = lambda s: {(t,): c for t, c in p.lam(s).items()}
    tests = {}

    tests["M associative, star antimultiplicative"] = all(
        (p.mulM(p.mulM(s, t), r) if p.mulM(s, t) else None)
        == (p.mulM(s, p.mulM(t, r)) if p.mulM(t, r) else None)
        for s in M for t in M for r in M) and all(
        (p.starM(p.mulM(s, t)) if p.mulM(s, t) else None)
        == p.mulM(p.starM(t), p.starM(s)) for s in M for t in M)

    ok = True
    for s in M:
        for t in M:
            r = p.mulM(s, t)
            lhs = p.Delta(r) if r else {}
            ok &= lhs == tmul(p.Delta(s), p.Delta(t), (p.mulM, p.mulM))
        ok &= p.Delta(p.starM(s)) == tstar(p.Delta(s), (p.starM, p.starM))
    tests["Delta multiplicative and involutive"] = ok

    tests["Delta coassociative"] = all(
        leg(p.Delta(s), 0, p.Delta) == leg(p.Delta(s), 1, p.Delta) for s in M)

    ok = True
    for s in M:
        left, right = {}, {}
        for (s1, s2), c in p.Delta(s).items():
            add(left, s2, c * p.haar(s1))
            add(right, s1, c * p.haar(s2))
        target = {t: p.haar(s) * c for t, c in oneM.items()} if p.haar(s) else {}
        ok &= left == target and right == target
    tests["Haar trace invariant on both sides"] = ok

    ok = True
    for s in M:
        for t in M:
            r = p.mulM(s, t)
            lhs = p.lam(r) if r else {}
            x = {(k,): c for k, c in p.lam(s).items()}
            y = {(k,): c for k, c in p.lam(t).items()}
            ok &= {(k,): c for k, c in lhs.items()} == tmul(x, y, (p.mulP,))
        ok &= p.lam(p.starM(s)) == {p.starP(k): c for k, c in p.lam(s).items()}
    tests["lambda multiplicative and involutive"] = ok

    ok = True
    for s in P:
        for t in P:
            r = p.mulP(s, t)
            lhs = p.delta(r) if r else {}
            ok &= lhs == tmul(p.delta(s), p.delta(t), (p.mulM, p.mulP))
        ok &= p.delta(p.starP(s)) == tstar(p.delta(s), (p.starM, p.starP))
    tests["delta multiplicative and involutive"] = ok

    tests["delta is a left coaction"] = all(
        leg(p.delta(s), 0, p.Delta) == leg(p.delta(s), 1, p.delta) for s in P)

    ok = True
    for s in M:
        lhs = {}
        for t, c in p.lam(s).items():
            for u, d in p.delta(t).items():
                add(lhs, u, c * d)
        ok &= lhs == leg(p.Delta(s), 1, lam1)
    tests["lambda equivariant"] = ok

    ok = True
    for s in P:
        g, x = s
        avg = {}
        for (s1, s2), c in p.delta(s).items():
            add(avg, s2, c * p.haar(s1))
        target = {}
        if g == p.e:
            for k in p.K:
                add(target, (p.e, mul(k, x)), Fraction(1, len(p.K)))
        ok &= avg == target
    tests["Haar expectation is averaging over K"] = ok

    grouplike = [g for g in p.G if all(p.b[k, g] == g for k in p.K)]
    count = onedim(p)
    tests["%d representations of dimension 1" % count] = (
        count == len(grouplike) * characters(p))
    atriv = all(p.a[g, k] == k for g in p.G for k in p.K)
    btriv = len(grouplike) == len(p.G)
    print("%s: |K|=%d, |Gamma|=%d, a %s, b %s, %d elements of Gamma fixed by K"
          % (p.name, len(p.K), len(p.G), "trivial" if atriv else "nontrivial",
             "trivial" if btriv else "nontrivial", len(grouplike)))
    for name, value in tests.items():
        print("  %-42s %s" % (name, "ok" if value else "FAILED"))
    return all(tests.values())


if __name__ == "__main__":
    c3 = (1, 2, 0)
    t2 = (1, 0, 2)
    c4 = (1, 2, 3, 0)
    s3 = [(1, 0, 2, 3), (1, 2, 0, 3)]
    pairs = [
        Pair("S3 = Z2 Z3", 3, [t2], [c3]),
        Pair("S3 = Z3 Z2", 3, [c3], [t2]),
        Pair("S4 = S3 Z4", 4, s3, [c4]),
        Pair("S4 = Z4 S3", 4, [c4], s3),
    ]
    results = [check(p) for p in pairs]
    print("all checks passed" if all(results) else "some checks FAILED")
