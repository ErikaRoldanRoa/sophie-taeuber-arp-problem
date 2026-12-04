#!/usr/bin/env python3
"""The three pieces of Proposition 6.1 as exact polygons, sharing no code with two_cuts_cells.py.

hex(n) = {max |z_i| <= n} is clipped (Sutherland-Hodgman, exact fractions, coordinates (z1, z2)) by the half-planes
P0: z2 >= alpha;  P1: z2 <= alpha, z1 >= beta;  P2: z2 <= alpha, z1 <= beta,  alpha = 2n - x, beta = (x - n)/4.
Each polygon's side tuple (a, b, c, d, e, f) is read off its edges (directions 0, 60, ..., 300 degrees, walked
counterclockwise); its area is 2st - a^2 - d^2 (s = a + b, t = c + d), and its shape class the smallest tuple of
its D6 orbit. Checked for every n <= NMAX and every x with n < x < 2n, 4 | x - n: areas (2n^2+e, 2n^2-e/2, 2n^2-e/2),
total 6n^2, three different classes. Then, against d3_results.json: the bound U(n) = min (3/2)|e| over these x is
never below the computed D_3(n), and the n where U(n) equals the lower bound ceil(3/2 delta_min(n)) of Corollary 5.2
(so that D_3(n) is proved) are listed; they must be exactly the computed n where the computed D_3(n) equals that lower
bound. Writes nothing.
    python3 two_cuts_polygons.py NMAX [results.json ...]   (several result files of d3_fast.py may be given)"""
import json
import math
import sys
from fractions import Fraction as Fr

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

DIRS = {(1, 0): 0, (0, 1): 1, (-1, 1): 2, (-1, 0): 3, (0, -1): 4, (1, -1): 5}

def hexagon(n):
    return [(Fr(n), Fr(0)), (Fr(0), Fr(n)), (Fr(-n), Fr(n)), (Fr(-n), Fr(0)), (Fr(0), Fr(-n)), (Fr(n), Fr(-n))]

def clip(poly, f, c):
    """keep {f(p) >= c}"""
    out = []
    for i in range(len(poly)):
        p, q = poly[i], poly[(i + 1) % len(poly)]
        fp, fq = f(p) - c, f(q) - c
        if fp >= 0:
            out.append(p)
        if (fp >= 0) != (fq >= 0) and fp != 0 and fq != 0:
            t = fp / (fp - fq)
            out.append((p[0] + t * (q[0] - p[0]), p[1] + t * (q[1] - p[1])))
    clean = []
    for p in out:
        if not clean or clean[-1] != p:
            clean.append(p)
    if len(clean) > 1 and clean[0] == clean[-1]:
        clean.pop()
    return clean

def tuple_of(poly):
    lens = [0] * 6
    for i in range(len(poly)):
        p, q = poly[i], poly[(i + 1) % len(poly)]
        d = (q[0] - p[0], q[1] - p[1])
        g = max(abs(d[0]), abs(d[1]))
        assert g != 0 and g.denominator == 1, ('edge', poly)
        u = (d[0] / g, d[1] / g)
        k = DIRS[(int(u[0]), int(u[1]))]
        assert lens[k] == 0, ('direction used twice: not convex', poly)
        lens[k] += int(g)
    return tuple(lens)

def area(t):
    a, b, c, d, e, f = t
    s, tt = a + b, c + d
    assert a + b == d + e and b + c == e + f, ('does not close', t)
    return 2 * s * tt - a * a - d * d

def canon(t):
    cands = []
    for base in (t, (t[0], t[5], t[4], t[3], t[2], t[1])):
        for k in range(6):
            cands.append(base[k:] + base[:k])
    return min(cands)

def pieces(n, x):
    a, b = 2 * n - x, (x - n) // 4
    H = hexagon(n)
    P0 = clip(H, lambda p: p[1], a)
    low = clip(H, lambda p: -p[1], -a)
    P1 = clip(low, lambda p: p[0], b)
    P2 = clip(low, lambda p: -p[0], -b)
    return P0, P1, P2

def delta_min(n):
    return min(abs(x * x - 3 * n * n) for x in range(n + 1, 2 * n))

def main():
    NMAX = int(sys.argv[1])
    d3 = {}
    for path in sys.argv[2:]:
        for k, v in json.load(open(path)).items():
            assert int(k) not in d3 or d3[int(k)] == v['D3'], ('two result files disagree at n =', k)
            d3[int(k)] = v['D3']
    checked = 0
    for n in range(2, NMAX + 1):
        for x in range(n + 4, 2 * n, 4):
            e = x * x - 3 * n * n
            ts = [tuple_of(P) for P in pieces(n, x)]
            ar = [area(t) for t in ts]
            assert ar == [2 * n * n + e, 2 * n * n - e // 2, 2 * n * n - e // 2] and sum(ar) == 6 * n * n, (n, x, ts, ar)
            cs = [canon(t) for t in ts]
            assert len(set(cs)) == 3, ('two congruent pieces', n, x, ts)
            checked += 1
    print(f'ALL OK: {checked} pairs (n, x), 2 <= n <= {NMAX}: areas (2n^2+e, 2n^2-e/2, 2n^2-e/2), three shape classes')
    if d3:
        proved, below = [], []
        for n in sorted(d3):
            if n > NMAX or n < 2:
                continue
            xs = list(range(n + 4, 2 * n, 4))
            if not xs:
                continue
            U = min(3 * abs(x * x - 3 * n * n) // 2 for x in xs)
            Lb = math.ceil(1.5 * delta_min(n))
            if U < d3[n]:
                below.append((n, U, d3[n]))
            if U == Lb:
                assert d3[n] == U, (n, U, d3[n])
                proved.append((n, U))
        print('upper bound below a computed D_3 (must be empty):', below)
        assert not below, below
        print(f'D_3(n) proved by the two bounds at {len(proved)} computed n:', [n for n, _ in proved])
        print('  their values:', [u for _, u in proved])
        attained = [n for n in sorted(d3) if 2 <= n <= NMAX and d3[n] == math.ceil(1.5 * delta_min(n))]
        print(f'computed n where Corollary 5.2 is attained ({len(attained)}):', attained)
        same = attained == [n for n, _ in proved]
        print('at each of them delta_min(n) is attained at an x with 4 | x - n (the two lists are equal):', same)
        assert same
        odd = [n for n in sorted(d3) if 2 <= n <= NMAX and delta_min(n) % 2 == 1]
        print(f'computed n with delta_min(n) odd: {len(odd)}; among them the bound is attained at:',
              [n for n in odd if n in attained], '(must be empty)')
        assert not [n for n in odd if n in attained]

if __name__ == '__main__':
    main()
