"""Top intersection numbers on the incidence variety of m-planes A,B in a
2m-plane E in C^(4m). Compute the pencil used in Section 12 by
fixed-point integration for a diagonal circle with distinct integer weights.
Coefficients are in ascending powers of t. All calculations use rational
arithmetic. Roots of the polynomial in t are tested by Sturm's theorem.
"""
from fractions import Fraction
from itertools import combinations
from math import comb, gcd, lcm, prod


def tangent_weight_product(chosen, ambient):
    return prod(y - x for x in chosen for y in ambient if y not in chosen)


def incidence_pencil(m, weights):
    n = 6 * m * m
    coefficients = [Fraction(0) for _ in range(n + 1)]
    for E in combinations(weights, 2 * m):
        horizontal = tangent_weight_product(E, weights)
        choices = [(sum(A), tangent_weight_product(A, E))
                   for A in combinations(E, m)]
        # det(S)^* has circle weight minus the sum of the weights of S.
        slope = -sum(E)
        for a, first in choices:
            for b, second in choices:
                shift = sum(E) - a - b
                denom = horizontal * first * second
                for j in range(n + 1):
                    numerator = comb(n, j) * slope**j * shift**(n - j)
                    coefficients[j] += Fraction(numerator, denom)
    while coefficients and coefficients[-1] == 0:
        coefficients.pop()
    return coefficients


def primitive(p):
    scale = lcm(*(c.denominator for c in p))
    coeff = [int(c * scale) for c in p]
    content = gcd(*coeff)
    return [c // content for c in coeff]


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def remainder(a, b):
    a = a.copy()
    while len(a) >= len(b):
        shift = len(a) - len(b)
        ratio = a[-1] / b[-1]
        for j, value in enumerate(b):
            a[j + shift] -= ratio * value
        trim(a)
    return a


def real_root_count(p):
    # Sign variations of the Sturm sequence at minus and plus infinity.
    seq = [p, [j * p[j] for j in range(1, len(p))]]
    while True:
        r = remainder(seq[-2], seq[-1])
        if not r:
            break
        seq.append([-y for y in r])
    def variations(x):
        signs = [(x ** (len(q) - 1) * q[-1]) > 0 for q in seq]
        return sum(a != b for a, b in zip(signs, signs[1:]))
    return variations(-1) - variations(1)


for m in (1, 2):
    p = incidence_pencil(m, list(range(4 * m)))
    assert p == incidence_pencil(m, [i * i + 1 for i in range(4 * m)])
    assert len(p) - 1 == 4 * m * m and all(c == 0 for c in p[1::2])
    roots = real_root_count(p)
    assert p[0] > 0 and p[-1] > 0 and roots == 0
    print(f"height {m}: degree {len(p) - 1}, real roots {roots}")
    print("  primitive coefficients in ascending powers of t^2:", primitive(p)[::2])
