"""Exact checks for the dihedral and extraspecial group-dual examples.

The arguments about all words in a free product are proved in the manuscript.
The finite checks here use integer matrices and rational traces.
"""
from fractions import Fraction

import numpy as np


def check_dihedral():
    x = np.array([[0, 1], [1, 0]], dtype=int)
    z = np.diag([1, -1])
    a = np.zeros((4, 4), dtype=int)
    b = a.copy()
    for matrix, top in [(a, x), (b, z)]:
        matrix[:2, :2] = top
        matrix[2:, 2:] = z
    c = np.eye(4, dtype=int)[[2, 3, 0, 1]]
    central = np.linalg.matrix_power(a @ b, 2)
    assert np.array_equal(central, np.diag([-1, -1, 1, 1]))
    assert all(matrix.trace() == 0 for matrix in (a, b, c))
    assert np.array_equal(central @ c @ central @ c, -np.eye(4, dtype=int))
    print("D8 * C2: the exhibited balanced point in dimension 4 sends [z,c] to -I.")


def check_extraspecial(n):
    # For z^e X^p Z^q, the Pauli matrix sends basis vector j to
    # (-1)^(e+q.j) times the basis vector j xor p.
    s = 2 ** n
    for e in range(2):
        for p in range(s):
            for q in range(s):
                trace = sum((-1) ** (e + (q & j).bit_count()) for j in range(s)) if p == 0 else 0
                character_sum = sum(
                    (-1) ** ((a & p).bit_count() + (b & q).bit_count())
                    for a in range(s) for b in range(s)
                )
                haar = Fraction(trace, 2 * s) + Fraction(character_sum, 2 * s * s)
                assert haar == int(e == 0 and p == 0 and q == 0)
    print(f"E_{n}: regular trace recovered on all {2*s*s} elements in dimension {s}.")


if __name__ == "__main__":
    check_dihedral()
    for n in range(1, 5):
        check_extraspecial(n)
