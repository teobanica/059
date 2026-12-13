"""Finite tests for the two scalar cocycles of Theorem 9.3.

Run python3 cocycles.py alongside matched.py. Phases are exponents in Z/22.
The first two examples change the section of a bicrossed product. The
last two examples use signs. For the Klein four groups, both multipliers
are asymmetric and give the example following Theorem 9.3.
The checks of the coproduct use products of the individual basis vectors.
The checks of the lifts use Laurent monomials in independent circle variables.
"""

from itertools import product
from matched import Pair, mul, inv

MOD = 22


def phases(pair, signs):
    a, b, e = pair.a, pair.b, pair.e
    gi = {g: j for j, g in enumerate(pair.G)}
    ki = {k: i for i, k in enumerate(pair.K)}

    def f(g, k):
        i, j = ki[k], gi[g]
        return j * (i**2 + i * j**2) % MOD if not signs else 0

    def sign(g, h, k):
        return MOD // 2 if signs and e not in (g, h, k) else 0

    def c(g, h, x):
        return (f(g, x) + f(h, a[inv(g), x]) - f(mul(g, h), x) + sign(g, h, x)) % MOD

    def t(g, k, x):
        return (f(g, mul(a[g, k], x)) - f(g, a[g, k]) - f(b[k, g], x)
                + sign(g, k, x)) % MOD
    return c, t


def identities(pair, c, t):
    G, K, a, b = pair.G, pair.K, pair.a, pair.b
    for g, h, j, x in product(G, G, G, K):
        assert (c(g, h, x) + c(mul(g, h), j, x)
                - c(h, j, a[inv(g), x]) - c(g, mul(h, j), x)) % MOD == 0
    for g, k, l, x in product(G, K, K, K):
        r = b[k, g]
        assert (t(g, k, a[r, l]) + t(g, mul(k, l), x)
                - t(g, k, mul(a[r, l], x)) - t(r, l, x)) % MOD == 0
    for g, h, k, x in product(G, G, K, K):
        j = a[h, k]
        p, r, s = a[g, j], b[j, g], b[k, h]
        assert (c(g, h, p) + t(g, j, x) + t(h, k, a[inv(r), x]) + c(r, s, x)
                - c(g, h, mul(p, x)) - t(mul(g, h), k, x)) % MOD == 0


def coproduct(pair, c, t):
    # A nonzero basis product is one basis vector times a phase.
    # In each of the expansions below the output keys are distinct.
    a = pair.a
    basis = list(product(pair.G, pair.K))

    def times(s, v):
        w = pair.mulM(s, v)
        if w is None:
            return None, 0
        return w, c(s[0], v[0], a[w])

    def delta(s):
        return {(v, w): t(v[0], v[1], a[w]) for v, w in pair.Delta(s)}

    def star(s):
        w = pair.starM(s)
        return w, -times(w, s)[1] % MOD

    def put(out, key, phase):
        assert key not in out
        out[key] = phase % MOD

    for s in basis:
        first, second, adjoint = {}, {}, {}
        for (x, y), z in delta(s).items():
            for (u, v), q in delta(x).items():
                put(first, (u, v, y), z + q)
            for (u, v), q in delta(y).items():
                put(second, (x, u, v), z + q)
            u, h = star(x)
            v, k = star(y)
            put(adjoint, (u, v), h + k - z)
        assert first == second
        w, r = star(s)
        assert adjoint == {k: (r + v) % MOD for k, v in delta(w).items()}
        for s2 in basis:
            lhs = {}
            for (x, y), z in delta(s).items():
                for (u, v), q in delta(s2).items():
                    f, i = times(x, u)
                    h, j = times(y, v)
                    if f is not None and h is not None:
                        put(lhs, (f, h), z + q + i + j)
            w, r = times(s, s2)
            rhs = {} if w is None else {k: (r + v) % MOD for k, v in delta(w).items()}
            assert lhs == rhs


def lifts(pair, c, t):
    G, K, a, b = pair.G, pair.K, pair.a, pair.b
    coords = [g for g in G if g != pair.e]
    # The pair (phase, powers) represents a function of x in K times z^powers.
    def z(g):
        return tuple(int(i == g) for i in coords)

    def F(g, h, x):
        return c(g, h, x), tuple(i - j for i, j in zip(z(mul(g, h)), z(g)))

    def B(p, h, x):
        k = a[inv(h), p]
        return t(h, k, x), z(b[k, h])

    def compose(outer, v, inner, w, h, x):
        y = a[inv(v), x] if outer is F else mul(v, x)
        phase, powers = inner(w, h, y)
        result = [0] * len(coords)
        for i, exponent in zip(coords, powers):
            if exponent:
                d, m = outer(v, i, x)
                phase += d * exponent
                for j, power in enumerate(m):
                    result[j] += power * exponent
        return phase % MOD, tuple(result)

    def ratio(lhs, rhs):
        assert lhs[1] == rhs[1]
        return (lhs[0] - rhs[0]) % MOD

    for g, h, i, x in product(G, G, G, K):
        assert compose(F, g, F, h, i, x) == F(mul(g, h), i, x)
    errors = set()
    for p, q, i in product(K, K, coords):
        k = a[inv(i), p]
        values = {ratio(compose(B, q, B, p, i, x), B(mul(p, q), i, x)) for x in K}
        assert values == {t(i, k, q)}
        errors.update(values)
    for g, j, h in product(G, K, coords):
        p, r = a[g, j], b[j, g]
        values = {ratio(compose(B, p, F, g, h, x), compose(F, r, B, j, h, x)) for x in K}
        assert values == {c(g, h, p)}
        errors.update(values)
    # A constant error vanishes on z_i at one site times its inverse at another.
    return len(errors - {0})


def klein():
    # K acts on the first two pairs of points and Gamma on the last two.
    def swap(i):
        p = list(range(8))
        p[i], p[i+1] = p[i+1], p[i]
        return tuple(p)

    pair = Pair("Z2^2 x Z2^2", 8, [swap(0), swap(2)], [swap(4), swap(6)])

    def c(g, h, x):
        return MOD // 2 * (g[4] != 4) * (h[6] != 6) * (x[0] != 0)

    def t(g, k, x):
        return MOD // 2 * (g[4] != 4) * (k[0] != 0) * (x[2] != 2)

    k, l, g, h = map(swap, (0, 2, 4, 6))
    assert all(pair.a[u, v] == v and pair.b[v, u] == u
               for u, v in product(pair.G, pair.K))
    assert c(g, h, k) != c(h, g, k)
    assert t(g, k, l) != t(g, l, k)
    check(pair, multipliers=(c, t))


def check(pair, signs=False, multipliers=None):
    c, t = multipliers if multipliers is not None else phases(pair, signs)
    assert any(c(g, h, k) for g, h, k in product(pair.G, pair.G, pair.K))
    assert any(t(g, k, l) for g, k, l in product(pair.G, pair.K, pair.K))
    identities(pair, c, t)
    coproduct(pair, c, t)
    count = lifts(pair, c, t)
    assert count > 0
    print(pair.name, "passed, distinct nonidentity rotations:", count)


if __name__ == "__main__":
    s3 = [(1, 0, 2, 3), (1, 2, 0, 3)]
    c4 = [(1, 2, 3, 0)]
    check(Pair("S4 = S3 Z4", 4, s3, c4))
    check(Pair("S4 = Z4 S3", 4, c4, s3))
    check(Pair("Z2 x Z2", 4, [s3[0]], [(0, 1, 3, 2)]), signs=True)
    klein()
