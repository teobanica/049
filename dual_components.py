"""Finite group duals: exact multiplicity, orbit and stationarity checks.

Run without arguments for the three examples in the manuscript. To use
restriction data for another marked finite group, run
    python3 dual_components.py restrictions.json K
The JSON object has a degrees list and a blocks list. Each block is a list of
rows indexed by the characters of one marked abelian subgroup. A row lists
their restriction multiplicities in the irreducibles, in degrees-list order.
"""
import argparse
import json
from fractions import Fraction
from math import gcd, lcm, prod
from pathlib import Path


def check_data(degrees, blocks):
    if not degrees or any(type(d) is not int or d < 1 for d in degrees):
        raise ValueError("degrees must be positive integers")
    if not blocks:
        raise ValueError("provide at least one restriction block")
    for block in blocks:
        if not block or any(len(row) != len(degrees) for row in block):
            raise ValueError("each block must have one column per irreducible")
        if any(type(n) is not int or n < 0 for row in block for n in row):
            raise ValueError("restriction multiplicities must be nonnegative integers")
        if [sum(column) for column in zip(*block)] != list(degrees):
            raise ValueError("the column sums of each block must equal the degrees")


def balanced_vectors(degrees, blocks, dimension):
    """Enumerate all solutions of the restriction equations with exact integers."""
    check_data(degrees, blocks)
    if type(dimension) is not int or dimension < 1:
        raise ValueError("the model dimension must be a positive integer")
    if any(dimension % len(block) for block in blocks):
        return []
    rows = [row for block in blocks for row in block]
    target = tuple(dimension // len(block) for block in blocks for _ in block)
    columns = list(zip(*rows))
    result = []

    def visit(index, remaining, prefix):
        if index == len(degrees):
            if not any(remaining):
                result.append(tuple(prefix))
            return
        column = columns[index]
        limit = min(left // a for left, a in zip(remaining, column) if a)
        for n in range(limit + 1):
            rest = tuple(left - n * a for left, a in zip(remaining, column))
            visit(index + 1, rest, prefix + [n])

    visit(0, target, [])
    return result


def orbit_invariants(pairs):
    multiplicities = tuple(sorted(n for _, n in pairs))
    pi1_order = gcd(*(degree for degree, _ in pairs))
    pi3_order = gcd(*(degree for degree, n in pairs if n >= 2))
    if sum(degree * n for degree, n in pairs) == 1:
        pi3_order = 1
    torus_product = prod(degree for degree, _ in pairs) if max(multiplicities) == 1 else None
    return multiplicities, pi1_order, pi3_order, torus_product


def degree_profiles(dimension, least_pair=(1, 1)):
    """Each stabilizer profile once, with pairs ordered lexicographically."""
    if dimension == 0:
        yield ()
        return
    for degree in range(1, dimension + 1):
        for copies in range(1, dimension // degree + 1):
            pair = (degree, copies)
            if pair >= least_pair:
                for rest in degree_profiles(dimension - degree * copies, pair):
                    yield (pair,) + rest


def compare_components(degrees, dimension, solutions):
    if not solutions:
        return {"components": 0, "homogeneity": "empty"}
    degree_profiles = set()
    necessary_profiles = set()
    for solution in solutions:
        pairs = tuple(sorted((d, n) for d, n in zip(degrees, solution) if n))
        degree_profiles.add(pairs)
        necessary_profiles.add(orbit_invariants(pairs))
    if len(degree_profiles) == 1:
        verdict = "homogeneous"
    elif len(necessary_profiles) != 1:
        verdict = "inhomogeneous"
    else:
        verdict = "unresolved by the computed orbit invariants"
    size = sum(d * d for d in degrees)
    count = len(solutions)
    regular_average = all(
        size * sum(column) == count * dimension * d
        for d, column in zip(degrees, zip(*solutions))
    )
    return {"components": count, "homogeneity": verdict,
            "equal_component_average_is_Haar": regular_average}


def one_missed_vectors(degrees, missed_column, dimension):
    order = sum(d * d for d in degrees)
    t = Fraction(dimension, order)
    start = [t * (d - z) for d, z in zip(degrees, missed_column)]
    if any(n.denominator != 1 for n in start):
        return []
    last = min(int(left) // (-z) for left, z in zip(start, missed_column) if z < 0)
    return [tuple(int(left) + j * z for left, z in zip(start, missed_column))
            for j in range(last + 1)]


def examples():
    for dimension in range(1, 6):
        profiles = list(degree_profiles(dimension))
        assert len(profiles) == len({orbit_invariants(p) for p in profiles})
        print("dimension", dimension, "distinct detected stabilizer profiles", len(profiles))
    # The D8 irreducibles have (r,s)=(+,+),(+,-),(-,+),(-,-), then the plane.
    d8 = ([1, 1, 1, 1, 2],
          [[[1, 1, 0, 0, 0], [0, 0, 0, 0, 1],
            [0, 0, 1, 1, 0], [0, 0, 0, 0, 1]],
           [[1, 0, 1, 0, 1], [0, 1, 0, 1, 1]]],
          [1, -1, -1, 1, 0])
    # For A5 use one C3 and one C5: all subgroups of each order are conjugate.
    a5 = ([1, 3, 3, 4, 5],
          [[[1, 1, 1, 2, 1], [0, 1, 1, 1, 2], [0, 1, 1, 1, 2]],
           [[1, 1, 1, 0, 1], [0, 1, 0, 1, 1], [0, 0, 1, 1, 1],
            [0, 0, 1, 1, 1], [0, 1, 0, 1, 1]]],
          [1, -1, -1, 0, 1])
    s3 = ([1, 1, 2], [[[1, 0, 1], [0, 1, 1]]], [1, 1, -1])
    for name, (degrees, blocks, z) in (("D8", d8), ("A5", a5), ("S3", s3)):
        for height in range(1, 5):
            dimension = height * lcm(*(len(block) for block in blocks))
            solutions = balanced_vectors(degrees, blocks, dimension)
            assert sorted(solutions) == sorted(one_missed_vectors(degrees, z, dimension))
            summary = compare_components(degrees, dimension, solutions)
            expected = "homogeneous" if name == "D8" and height == 1 else "inhomogeneous"
            assert summary["homogeneity"] == expected
            print(name, "height", height, summary)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("restrictions", nargs="?", type=Path)
    parser.add_argument("dimension", nargs="?", type=int)
    args = parser.parse_args()
    if args.restrictions is None and args.dimension is None:
        examples()
    elif args.restrictions is None or args.dimension is None:
        parser.error("supply both restrictions.json and a matrix dimension")
    else:
        data = json.loads(args.restrictions.read_text())
        reps = balanced_vectors(data["degrees"], data["blocks"], args.dimension)
        print(json.dumps(compare_components(data["degrees"], args.dimension, reps), indent=2))
