"""Rational cohomology rings of some model space components.

Part 1. For the unitary quotients U_K/H of Section 7, with H a product of
unitary groups U_n acting on C^n tensor C^e, list the multisets of pairs (e,n)
with sum e*n = K which are not separated by the invariants in the proof
(multiplicities, pi_1, pi_3, degree product) of
Proposition 7.5, for K <= 6. In the remaining
case K = 6 compute the even rational cohomology H^*(BH)/(c_1,...,c_K) and the
binary quintic form l -> l^5 on H^2 with values in the top degree H^10.

Part 2. For Z_2 x D_infinity with its 2 Klein four orbit subgroups, at height
one, check the facts used in Theorem 12.1: the Poincare polynomial of the
model space, the nonvanishing of (x_1-x_2)^2 in H^4 of the flag manifold of
C^4, and the list of compact equal rank homogeneous spaces having the same
Poincare polynomial, each of which has a 2-sphere factor.
"""
from fractions import Fraction
from itertools import combinations_with_replacement
from math import gcd, prod
from functools import reduce


# ---------- exact polynomial arithmetic ----------
def pmul(p, q):
    r = {}
    for a, x in p.items():
        for b, y in q.items():
            m = tuple(i + j for i, j in zip(a, b))
            r[m] = r.get(m, 0) + x * y
    return {m: c for m, c in r.items() if c}


def monomials(d, degs):
    out = []

    def rec(i, rem, cur):
        if i == len(degs):
            if rem == 0:
                out.append(tuple(cur))
            return
        for e in range(rem // degs[i] + 1):
            rec(i + 1, rem - e * degs[i], cur + [e])
    rec(0, d, [])
    return out


class Quotient:
    """Graded quotient Q[generators]/(relations), degrees in units of 2."""

    def __init__(self, degs, rels, top):
        self.degs = degs
        self.rels = [(sum(a * b for a, b in zip(next(iter(r)), degs)), r)
                     for r in rels if r]
        self.data = {d: self._build(d) for d in range(top + 1)}

    def _build(self, d):
        ms = monomials(d, self.degs)
        idx = {m: i for i, m in enumerate(ms)}
        piv = {}
        for dr, r in self.rels:
            if dr > d:
                continue
            for m in monomials(d - dr, self.degs):
                v = {}
                for mm, c in r.items():
                    k = idx[tuple(a + b for a, b in zip(m, mm))]
                    v[k] = v.get(k, 0) + c
                self._insert(v, piv)
        free = [i for i in range(len(ms)) if i not in piv]
        return ms, idx, piv, free

    @staticmethod
    def _reduce(v, piv):
        v = {k: Fraction(c) for k, c in v.items() if c}
        while True:
            ks = [k for k in v if k in piv]
            if not ks:
                return v
            c = min(ks)
            f = v[c]
            for k, x in piv[c].items():
                v[k] = v.get(k, 0) - f * x
            v = {k: x for k, x in v.items() if x}

    def _insert(self, v, piv):
        v = self._reduce(v, piv)
        if v:
            c = min(v)
            f = v[c]
            piv[c] = {k: x / f for k, x in v.items()}
            # keep the pivot rows reduced with respect to each other
            for c2 in list(piv):
                if c2 != c and c in piv[c2]:
                    g = piv[c2][c]
                    row = dict(piv[c2])
                    for k, x in piv[c].items():
                        row[k] = row.get(k, 0) - g * x
                    piv[c2] = {k: x for k, x in row.items() if x}

    def dim(self, d):
        return len(self.data[d][3])

    def coords(self, poly, d):
        ms, idx, piv, free = self.data[d]
        v = self._reduce({idx[m]: c for m, c in poly.items()}, piv)
        return [v.get(i, Fraction(0)) for i in free]


# ---------- Part 1 ----------
def pair_multisets(K):
    pairs = sorted((e, n) for e in range(1, K + 1) for n in range(1, K + 1) if e * n <= K)
    out = []

    def rec(rem, start, cur):
        if rem == 0:
            out.append(tuple(cur))
            return
        for i in range(start, len(pairs)):
            e, n = pairs[i]
            if e * n <= rem:
                rec(rem - e * n, i, cur + [(e, n)])
    rec(K, 0, [])
    return out


def old_invariants(P, K):
    mult = tuple(sorted(n for e, n in P))
    g1 = reduce(gcd, [e for e, n in P])
    g3 = reduce(gcd, [e for e, n in P if n >= 2], 0)
    det = K * prod(e for e, n in P) // g1 ** 2 if all(n == 1 for e, n in P) else None
    return mult, g1, g3, det


def even_cohomology(P, K):
    degs, factors = [], []
    for e, n in P:
        factors.append((e, n, len(degs)))
        degs += list(range(1, n + 1))
    N = len(degs)
    unit = {tuple([0] * N): Fraction(1)}
    total = unit
    for e, n, start in factors:
        c = dict(unit)
        for i in range(n):
            m = [0] * N
            m[start + i] = 1
            c[tuple(m)] = Fraction(1)
        for _ in range(e):
            total = pmul(total, c)
    rels = [{m: c for m, c in total.items()
             if sum(a * b for a, b in zip(m, degs)) == i} for i in range(1, K + 1)]
    rank = sum(n for e, n in P)
    top = rank * (rank + 1) // 2 - sum(n * (n + 1) // 2 for e, n in P)
    return Quotient(tuple(degs), rels, top), top


def binary_top_form(Q, top):
    ms, idx, piv, free = Q.data[1]
    u, v = [ms[i] for i in free]
    coeffs = []
    for i in range(top + 1):
        m = tuple(i * a + (top - i) * b for a, b in zip(u, v))
        binom = prod(range(top - i + 1, top + 1)) // prod(range(1, i + 1))
        coeffs.append(binom * Q.coords({m: Fraction(1)}, top)[0])
    return coeffs        # coefficient of s^i t^(top-i)


def poly_divmod(a, b):
    a = a[:]
    q = [Fraction(0)] * (len(a) - len(b) + 1)
    for i in range(len(a) - len(b), -1, -1):
        q[i] = a[i + len(b) - 1] / b[-1]
        for j, x in enumerate(b):
            a[i + j] -= q[i] * x
    return q, a[:len(b) - 1]


def poly_gcd(a, b):
    def trim(p):
        while p and p[-1] == 0:
            p = p[:-1]
        return p
    a, b = trim(a), trim(b)
    while b:
        a, b = b, trim(poly_divmod(a, b)[1])
    return [x / a[-1] for x in a]


def root_pattern(coeffs):
    """Multiplicities of the roots of a binary form, over the complex numbers."""
    p = coeffs[:]
    inf = 0
    while p and p[-1] == 0:      # roots at t = 0 correspond to missing top powers of s
        p = p[:-1]
        inf += 1
    pattern = []
    while len(p) > 1:
        g = poly_gcd(p, [i * p[i] for i in range(1, len(p))])
        distinct = len(p) - len(g)
        pattern.append(distinct)
        p = g
    mults = []
    for k in range(len(pattern)):
        nxt = pattern[k + 1] if k + 1 < len(pattern) else 0
        mults += [k + 1] * (pattern[k] - nxt)
    if inf:
        mults.append(inf)
    return sorted(mults)


def part1():
    print("Part 1: unitary quotients U_K/H")
    for K in range(2, 7):
        groups = {}
        for P in pair_multisets(K):
            groups.setdefault(old_invariants(P, K), []).append(P)
        coll = [g for g in groups.values() if len(g) > 1]
        print(f"K = {K}: {len(pair_multisets(K))} multisets, {len(coll)} unresolved by the old invariants")
        for g in coll:
            for P in g:
                Q, top = even_cohomology(P, K)
                hil = [Q.dim(d) for d in range(top + 1)]
                f = binary_top_form(Q, top)
                print(f"   {P}: Hilbert function {hil}")
                print(f"      top form coefficients of s^i t^(5-i): {[str(x) for x in f]}")
                print(f"      root multiplicities: {root_pattern(f)}")


# ---------- Part 2 ----------
def part2():
    print("Part 2: Z_2 x D_infinity with Klein four orbit subgroups, height one")
    # H^*(M) = Q[x1..x4,z,w]/(e1..e4, (z-x1)(z-x2), (w-x3)(w-x4)), all of degree 2
    N = 6
    def g(i):
        m = [0] * N
        m[i] = 1
        return {tuple(m): Fraction(1)}
    def add(p, q, s=1):
        r = dict(p)
        for m, c in q.items():
            r[m] = r.get(m, 0) + s * c
        return {m: c for m, c in r.items() if c}
    unit = {tuple([0] * N): Fraction(1)}
    total = unit
    for i in range(4):
        total = pmul(total, add(unit, g(i)))
    rels = [{m: c for m, c in total.items() if sum(m) == k} for k in range(1, 5)]
    rels.append(pmul(add(g(4), g(0), -1), add(g(4), g(1), -1)))
    rels.append(pmul(add(g(5), g(2), -1), add(g(5), g(3), -1)))
    Q = Quotient(tuple([1] * N), rels, 9)
    hil = [Q.dim(d) for d in range(9)]
    target = [1]
    for f in ([1, 1, 1, 1], [1, 1, 1], [1, 1], [1, 1], [1, 1]):
        new = [0] * (len(target) + len(f) - 1)
        for i, a in enumerate(target):
            for j, b in enumerate(f):
                new[i + j] += a * b
        target = new
    print("   Hilbert function of H^*(M;Q):", hil)
    print("   coefficients of [4][3][2]^3:  ", target, "equal:", hil == target)
    # (x1-x2)^2 in H^4 of the flag manifold
    flag = {(0, 0, 0, 0): Fraction(1)}
    for i in range(4):
        m = [0, 0, 0, 0]
        m[i] = 1
        flag = pmul(flag, {(0, 0, 0, 0): Fraction(1), tuple(m): Fraction(1)})
    F = Quotient((1, 1, 1, 1), [{m: c for m, c in flag.items() if sum(m) == k} for k in range(1, 5)], 6)
    sq = {(2, 0, 0, 0): Fraction(1), (1, 1, 0, 0): Fraction(-2), (0, 2, 0, 0): Fraction(1)}
    print("   H^*(Fl_4) Hilbert function:", [F.dim(d) for d in range(7)])
    print("   (x1-x2)^2 is nonzero in H^4(Fl_4):", any(F.coords(sq, 2)))
    # equal rank irreducible pieces G_i/H_i with G_i in A1, A2, A3, B2:
    # (name, complex dimension, exponents of (Phi_2, Phi_3, Phi_4))
    pieces = [("P1", 1, (1, 0, 0)), ("P2", 2, (0, 1, 0)), ("Fl3", 3, (1, 1, 0)),
              ("P3", 3, (1, 0, 1)), ("Gr2(C4)", 4, (0, 1, 1)), ("Fl(1,1,2)", 5, (1, 1, 1)),
              ("Fl4", 6, (2, 1, 1)), ("Sp2/T", 4, (2, 0, 1)), ("Sp2/U2", 3, (1, 0, 1)),
              ("S4", 2, (0, 0, 1))]
    found = []
    def rec(start, dim, ex, cur):
        if dim == 8 and ex == (4, 1, 1):
            found.append(cur)
            return
        for i in range(start, len(pieces)):
            nm, d, e = pieces[i]
            ne = tuple(a + b for a, b in zip(ex, e))
            if dim + d <= 8 and ne[0] <= 4 and ne[1] <= 1 and ne[2] <= 1:
                rec(i, dim + d, ne, cur + [nm])
    rec(0, 0, (0, 0, 0), [])
    print(f"   homogeneous candidates with Poincare polynomial [4][3][2]^3: {len(found)}")
    for c in found:
        print("     ", " x ".join(c))
    print("   every candidate has a P1 factor:", all("P1" in c for c in found))


if __name__ == "__main__":
    part1()
    part2()
