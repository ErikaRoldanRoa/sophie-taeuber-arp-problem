#!/usr/bin/env python3
"""Proposition 2.6: c(k) = 1 for k in {1, 2, 3, 5}, and c(k) >= 2 for every other k >= 1.

Checks the proof as written. A convex polyiamond is a quadruple (s, t, a, d) with s, t >= 1,
0 <= a, d <= min(s, t), not a = d = s = t; its side tuple is (a, s - a, t - d, d, s - d, t - a), its area
2st - a^2 - d^2, and its congruence class the least of the six cyclic shifts of the tuple and of its reversal.

1. Every quadruple of area at most 5 has s, t <= 5 (the area is at least max(s, t)); listing all of them
   gives 1, 1, 1, 2, 1 classes of areas 1 to 5.
2. For every k with 4 <= k <= K and k != 5, the two quadruples the proof names are valid, have area k, and
   lie in different classes.
3. Control: at k = 5 the same construction gives two quadruples of one class, as it must since c(5) = 1.

    python3 ck_pairs_check.py [K]        # K: default 200000
"""
import sys


def valid(q):
    s, t, a, d = q
    return s >= 1 and t >= 1 and 0 <= a <= min(s, t) and 0 <= d <= min(s, t) and not (a == d == s == t)


def area(q):
    s, t, a, d = q
    return 2 * s * t - a * a - d * d


def cls(q):
    s, t, a, d = q
    tup = (a, s - a, t - d, d, s - d, t - a)
    rev = tup[::-1]
    return min(min(x[i:] + x[:i] for i in range(6)) for x in (tup, rev))


def pair(k):
    """The two quadruples of area k named in the proof of Proposition 2.6."""
    if k == 4:
        return (2, 2, 0, 2), (1, 2, 0, 0)
    if k % 2 == 0:
        m = k // 2
        return (1, m, 0, 0), ((2, m // 2, 0, 0) if m % 2 == 0 else (2, (m + 1) // 2, 1, 1))
    first = (1, (k + 1) // 2, 1, 0)
    if k % 6 == 5:
        return first, (3, (k + 1) // 6, 1, 0)
    if k % 6 == 1:
        return first, (3, (k + 5) // 6, 1, 2)
    return first, (3, (k + 9) // 6, 3, 0)


if not __debug__:
    sys.exit('run without -O: the checks are assert statements')
K = int(sys.argv[1]) if len(sys.argv) > 1 else 200000

classes = {k: set() for k in range(1, 6)}
for s in range(1, 6):
    for t in range(1, 6):
        for a in range(0, min(s, t) + 1):
            for d in range(0, min(s, t) + 1):
                q = (s, t, a, d)
                if valid(q) and area(q) <= 5:
                    classes[area(q)].add(cls(q))
counts = [len(classes[k]) for k in range(1, 6)]
assert counts == [1, 1, 1, 2, 1], counts
print('classes of areas 1 to 5:', counts)

for k in range(4, K + 1):
    if k == 5:
        continue
    p, q = pair(k)
    assert valid(p) and valid(q), (k, p, q)
    assert area(p) == k and area(q) == k, (k, p, q)
    assert cls(p) != cls(q), (k, p, q)
print(f'every k with 4 <= k <= {K}, k != 5: the two quadruples of the proof are valid, of area k, not congruent')

p, q = pair(5)
assert valid(p) and valid(q) and area(p) == area(q) == 5 and cls(p) == cls(q), (p, q)
print(f'control k = 5: {p} and {q} are valid, of area 5, and congruent (side tuples {cls(p)}, {cls(q)})')
