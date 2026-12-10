"""Checks for the cyclic free products and their flag manifolds.

1. For Gamma = Z_2 * Z_2: for the product of the Haar measures on CP^1 x CP^1, the number
   t = |<xi_1, xi_2>|^2 is uniform on [0,1], and cos(k theta) = T_k(2t - 1), with T_k the Chebyshev
   polynomials. We compute exactly the integrals of T_k(2t - 1) over [0,1], which must all vanish
   for a stationary measure, and find nonzero values for k even.
2. In the symmetric power construction: if mu^2 is a primitive n-th root of unity and n
   divides d, the numbers mu^(-2j), j = 0..d-1, run d/n times over the n-th roots of unity. We check
   this on exponents, for all n, d <= 24.
3. For Gamma = Z_2 * Z_3 = PSL_2(Z), with d = 6: we take A_1 = [[0,-1],[1,0]] and
   A_2 = [[0,-1],[1,1]], which are lifts of elliptic generators of orders 2 and 3, and compute exactly
   the integer matrices S(A_i) = Sym^5(A_i). We check that S(A_1)^2 and S(A_2)^3 are the scalars
   mu_i^(2(d-1)) and mu_i^(3(d-1)), so that rho(g_i) = mu_i^(1-d) S(A_i) has orders 2 and 3, and that
   S(w) is not scalar for all the reduced words w of length <= 12, as predicted by faithfulness.
"""
from fractions import Fraction as F
from itertools import product
from math import comb


def chebyshev(k):
    """coefficients of T_k, lowest degree first"""
    a, b = [F(1)], [F(0), F(1)]
    if k == 0:
        return a
    for _ in range(k - 1):
        c = [F(0)] + [2 * x for x in b]
        for i, x in enumerate(a):
            c[i] -= x
        a, b = b, c
    return b


def haar_moment(k):
    """int_0^1 T_k(2t-1) dt = (1/2) int_{-1}^1 T_k(s) ds"""
    return sum(c * (F(1, i + 1) - F((-1) ** (i + 1), i + 1)) for i, c in enumerate(chebyshev(k))) / 2


def balanced_exponents(n, d):
    """for each primitive n-th root of unity w^a, the exponents -a j modulo n, with j = 0..d-1, take each value d/n times"""
    for a in range(1, n + 1):
        if any(a % p == 0 and n % p == 0 for p in range(2, n + 1)):
            continue
        counts = [0] * n
        for j in range(d):
            counts[(-a * j) % n] += 1
        if counts != [d // n] * n:
            return False
    return True


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def sym(A, m):
    """matrix of Sym^m(A) on the monomials x^(m-j) y^j, with x -> a x + c y, y -> b x + d y"""
    (a, b), (c, d) = A
    def poly_pow(p, e):
        r = [1]
        for _ in range(e):
            r = [sum(r[i] * p[k - i] for i in range(len(r)) if 0 <= k - i < len(p)) for k in range(len(r) + len(p) - 1)]
        return r
    M = [[0] * (m + 1) for _ in range(m + 1)]
    for j in range(m + 1):
        # image of x^(m-j) y^j: (a x + c y)^(m-j) (b x + d y)^j, coefficients in powers of y
        p = [a, c]
        q = [b, d]
        r = poly_pow(p, m - j)
        s = poly_pow(q, j)
        t = [sum(r[i] * s[k - i] for i in range(len(r)) if 0 <= k - i < len(s)) for k in range(m + 1)]
        for k in range(m + 1):
            M[k][j] = t[k]
    return M


def is_scalar(M):
    n = len(M)
    return all(M[i][j] == (M[0][0] if i == j else 0) for i in range(n) for j in range(n))


def main():
    print("1. Z_2*Z_2 with the product Haar measure: int cos(k theta) for k = 1..8:",
          [str(haar_moment(k)) for k in range(1, 9)])
    print("2. symmetric power spectra balanced for all n | d <= 24:",
          all(balanced_exponents(n, d) for d in range(2, 25) for n in range(2, d + 1) if d % n == 0))
    d = 6
    A1, A2 = [[0, -1], [1, 0]], [[0, -1], [1, 1]]
    S1, S2 = sym(A1, d - 1), sym(A2, d - 1)
    S1sq, S2cube = matmul(S1, S1), matmul(matmul(S2, S2), S2)
    # mu_1 = i: mu_1^(2(d-1)) = i^10 = -1;  mu_2 = exp(i pi/3): mu_2^(3(d-1)) = exp(5 i pi) = -1
    print("3. PSL_2(Z), d=6: S(A_1)^2 = -1:", S1sq == [[-int(i == j) for j in range(d)] for i in range(d)],
          " S(A_2)^3 = -1:", S2cube == [[-int(i == j) for j in range(d)] for i in range(d)])
    S2inv = matmul(S2, S2)  # = -S(A_2)^{-1}, the sign being irrelevant for scalarity
    letters = {"a": S1, "b": S2, "B": S2inv}
    count, bad = 0, 0
    for L in range(1, 13):
        for start in ("a", "b"):
            # reduced words alternate between a and b^{+-1}
            for choices in product("bB", repeat=(L + (start == "b")) // 2):
                word, c = [], iter(choices)
                for t in range(L):
                    word.append("a" if (t % 2 == 0) == (start == "a") else next(c))
                M = letters[word[0]]
                for x in word[1:]:
                    M = matmul(M, letters[x])
                count += 1
                bad += is_scalar(M)
    print(f"   reduced words of length <= 12: {count}, with S(w) scalar: {bad}")


if __name__ == "__main__":
    main()
