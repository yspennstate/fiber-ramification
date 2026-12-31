from collections import Counter
from itertools import product
from math import lcm, prod

LEVELS = (1, -8, 2)
OPTIONS = tuple(product(LEVELS, range(2, 7)))


def branch_lengths(factors, level):
    """Enumerate local monodromy orbits on all root determinations."""
    degrees = tuple(n for b, n in factors)
    states = set(product(*(range(n) for n in degrees)))
    lengths = []

    while states:
        start = min(states)
        current = start
        length = 0
        while True:
            assert current in states
            states.remove(current)
            length += 1
            current = tuple(
                (v + int(b == level)) % n
                for v, (b, n) in zip(current, factors)
            )
            if current == start:
                break
        lengths.append(length)

    return lengths


def verify(factors):
    M = prod(n for b, n in factors)
    local_ramification = {}
    lengths_by_level = {}

    for level in LEVELS:
        lengths = branch_lengths(factors, level)
        lengths_by_level[level] = lengths
        assert sum(lengths) == M

        active = [n for b, n in factors if b == level]
        ell = lcm(*active) if active else 1

        assert len(lengths) == M // ell
        assert set(lengths) == {ell}

        actual = sum(e - 1 for e in lengths)
        predicted = M - M // ell
        assert actual == predicted
        local_ramification[level] = actual

    # At target -2, x=1 is double and x=-2 is simple.
    assert 1**3 - 3 * 1 + 2 == 0
    assert 3 * 1**2 - 3 == 0
    assert 6 * 1 != 0
    assert (-2)**3 - 3 * (-2) + 2 == 0
    assert 3 * (-2)**2 - 3 != 0

    excess = 0
    zero_degree = 0
    distinct_points = 0

    for level, multiplicity in ((1, 2), (-8, 1)):
        for e in lengths_by_level[level]:
            order = multiplicity * e
            zero_degree += order
            distinct_points += 1
            excess += order - 1

    assert zero_degree == 3 * M
    assert excess == zero_degree - distinct_points

    R = sum(local_ramification.values())
    structural = R + M
    degree_bound = M + sum(
        (n - 1) * (M // n) for b, n in factors
    )

    assert excess == M + local_ramification[1] + local_ramification[-8]
    assert structural - excess == local_ramification[2]
    assert excess <= structural <= degree_bound

    levels = [b for b, n in factors]
    shared = len(set(levels)) < len(levels)
    missed = 2 in levels

    # Two independent negative controls.
    assert (structural < degree_bound) == shared
    assert (excess < structural) == missed
    assert (excess == degree_bound) == (not shared and not missed)

    return excess, structural, degree_bound, shared, missed


assert verify(((1, 2), (-8, 3)))[:3] == (13, 13, 13)
assert verify(((1, 2), (1, 3)))[:3] == (11, 11, 13)
assert verify(((2, 2), (-8, 3)))[:3] == (10, 13, 13)

counts = Counter()

for r in range(1, 4):
    for factors in product(OPTIONS, repeat=r):
        E, structural, bound, shared, missed = verify(factors)
        counts["cases"] += 1
        counts["structural_equality"] += int(E == structural)
        counts["degree_equality"] += int(E == bound)
        counts["shared_level_losses"] += int(shared)
        counts["missed_level_losses"] += int(missed)

expected = {
    "cases": 3615,
    "structural_equality": 1110,
    "degree_equality": 60,
    "shared_level_losses": 2700,
    "missed_level_losses": 2505,
}

assert dict(counts) == expected

for key in expected:
    print(key, counts[key])

print("PASS: exact normalized branch enumeration")
