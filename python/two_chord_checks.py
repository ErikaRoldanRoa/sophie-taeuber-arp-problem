#!/usr/bin/env python3
"""Checks of two results of the paper (shares no code with d3_fast.py), with pieces as exact polygons and
congruence by side tuples (canonical form under the 12 symmetries of the lattice):

  defect3   for every n <= NMAX, among ALL partitions of hex(n) by two chords (crossing or not) into three pairwise
            non-congruent pieces, the smallest defect is <= 3 exactly when x^2 - 3n^2 = -2 has a solution with
            4 | x - n, and then it is 3 (with Proposition 4.6, Y-partitions are >= 12n - 5).
  parallel  for 4 <= n <= NMAX, x = floor(n sqrt 3): the chords z2 = n - (x - n) (piece z2 >= .) and z2 = -(n - (x + 1 - n))
            (piece z2 <= .) give three pairwise non-congruent convex pieces, of areas x^2 - n^2, (x + 1)^2 - n^2 and the
            rest, with defect at most 4x - 1 (so < 4 sqrt(3) n) and < 8n - 2.
Coordinates (z1, z2), z3 = -z1 - z2; hex(n) = {|z1|, |z2|, |z3| <= n}; unit triangles = twice the area.
    python3 two_chord_checks.py defect3 NMAX
    python3 two_chord_checks.py parallel NMAX
Negative controls (a check that cannot fail checks nothing): `defect3 NMAX --control` takes the criterion with
4 | x - n + 2 and must find exceptions; `parallel NMAX --control` cuts off m1 strips on both sides and must find the two
trapezoids congruent.
    python3 two_chord_checks.py defect3|parallel NMAX --control"""
import sys, math

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

def clip(poly, h):
    c1, c2, k = h
    out = []
    for i in range(len(poly)):
        P, Q = poly[i], poly[(i + 1) % len(poly)]
        fP, fQ = c1 * P[0] + c2 * P[1] - k, c1 * Q[0] + c2 * Q[1] - k
        if fP >= 0:
            out.append(P)
        if (fP > 0 and fQ < 0) or (fP < 0 and fQ > 0):
            n0, n1, den = fP * (Q[0] - P[0]), fP * (Q[1] - P[1]), fP - fQ
            assert n0 % den == 0 and n1 % den == 0
            out.append((P[0] + n0 // den, P[1] + n1 // den))
    return out

def cells(poly):
    s = 0
    for i in range(len(poly)):
        (a, b), (c, d) = poly[i], poly[(i + 1) % len(poly)]
        s += a * d - b * c
    return abs(s)

# the six lattice directions in (z1, z2) coordinates, counterclockwise in the plane
DIRS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]

def tuple_of(poly):
    """Side lengths of a convex lattice polygon along the six directions, counterclockwise, starting at direction 0."""
    pts = [p for i, p in enumerate(poly) if p != poly[i - 1]]
    s = 0
    for i in range(len(pts)):
        (a, b), (c, d) = pts[i], pts[(i + 1) % len(pts)]
        s += a * d - b * c
    if s < 0:
        pts = pts[::-1]
    lens = [0] * 6
    for i in range(len(pts)):
        dx, dy = pts[(i + 1) % len(pts)][0] - pts[i][0], pts[(i + 1) % len(pts)][1] - pts[i][1]
        g = math.gcd(abs(dx), abs(dy))
        u = (dx // g, dy // g)
        assert u in DIRS, ('not a lattice direction', u)
        lens[DIRS.index(u)] += g
    return tuple(lens)

def canon(t):
    cand = []
    for r in (t, t[::-1]):
        for k in range(6):
            cand.append(r[k:] + r[:k])
    return min(cand)

def hexagon(n):
    return [(n, 0), (0, n), (-n, n), (-n, 0), (0, -n), (n, -n)]

def halfplanes(n):
    H = []
    for c in range(-(n - 1), n):
        H += [(1, 0, c), (-1, 0, -c), (0, 1, c), (0, -1, -c), (-1, -1, c), (1, 1, -c)]
    return H

def two_chord_partitions(n):
    """Yield the three pieces (polygons) of every partition by two chords; up to symmetry the first chord's piece is
    z1 >= a."""
    hx = hexagon(n)
    for a in range(-(n - 1), n):
        P1 = clip(hx, (1, 0, a))
        side = clip(hx, (-1, 0, -a))
        for w in range(-(n - 1), n):
            for lo, hi, kind in (((-1, -1, w), (1, 1, -w), 'z3'), ((0, 1, w), (0, -1, -w), 'z2')):
                z2v = -a - w if kind == 'z3' else w
                z3v = w if kind == 'z3' else -a - w
                if max(abs(a), abs(z2v), abs(z3v)) > n - 1:
                    continue
                yield P1, clip(side, lo), clip(side, hi)
    H = halfplanes(n)
    for a in range(-(n - 1), n):
        A = clip(hx, (1, 0, a))
        for h2 in H:
            if cells(clip(A, h2)) != 0:
                continue
            B = clip(hx, h2)
            M = clip(clip(hx, (-1, 0, -a)), (-h2[0], -h2[1], -h2[2]))
            if cells(M) == 0 or cells(B) == 0:
                continue
            yield A, B, M

CONTROL = '--control' in sys.argv

def run_defect3(NMAX):
    bad, total = [], 0
    for n in range(2, NMAX + 1):
        T = 6 * n * n
        best = None
        for pcs in two_chord_partitions(n):
            ar = [cells(p) for p in pcs]
            assert sum(ar) == T
            d = max(ar) - min(ar)
            total += 1
            if d <= 3 and (best is None or d < best):
                if len({canon(tuple_of(p)) for p in pcs}) == 3:
                    best = d
        crit = any(x * x - 3 * n * n == -2 and (x - n + (2 if CONTROL else 0)) % 4 == 0 for x in range(n + 1, 2 * n))
        ok = (best == 3) if crit else (best is None)
        if not ok:
            bad.append((n, best, crit))
    if CONTROL:
        print(f'defect3 CONTROL (criterion shifted by 2): {len(bad)} exceptions, the first {bad[:3]}')
        assert bad, 'the control found no exception'
        return
    print(f'defect3: {total} two-chord partitions, 2 <= n <= {NMAX}; pairwise non-congruent ones of defect <= 3 occur'
          f' exactly at the n with x^2 - 3n^2 = -2, 4 | x - n, and have defect 3: {not bad}')
    print('exceptions (must be empty):', bad)
    assert not bad

def run_parallel(NMAX):
    worst = 0
    for n in range(4, NMAX + 1):
        x = math.isqrt(3 * n * n)
        m1, m2 = x - n, x + 1 - n
        if CONTROL:
            m2 = m1
        assert 1 <= m1 <= m2 <= n - 1
        hx = hexagon(n)
        A = clip(hx, (0, 1, n - m1))                      # z2 >= n - m1: m1 strips
        B = clip(hx, (0, -1, n - m2))                     # z2 <= -(n - m2): m2 strips
        M = clip(clip(hx, (0, -1, -(n - m1))), (0, 1, -(n - m2)))
        ar = [cells(A), cells(B), cells(M)]
        if CONTROL:
            assert len({canon(tuple_of(p)) for p in (A, B)}) == 1, ('the control: the two equal cuts were not found congruent', n)
            continue
        assert ar == [x * x - n * n, (x + 1) ** 2 - n * n, 6 * n * n - (x * x - n * n) - ((x + 1) ** 2 - n * n)], (n, ar)
        assert len({canon(tuple_of(p)) for p in (A, B, M)}) == 3, ('congruent pieces', n)
        assert sorted(sum(1 for v in tuple_of(p) if v) for p in (A, B, M)) == [4, 4, 6], n
        D = max(ar) - min(ar)
        u, v = 3 * n * n - x * x, (x + 1) ** 2 - 3 * n * n
        assert u > 0 and v > 0 and u + v == 2 * x + 1 and D == max(u + v, 2 * u - v, 2 * v - u), (n, D, u, v)
        assert D <= 4 * x - 1 and D < 4 * math.sqrt(3) * n and D < 8 * n - 2, (n, D)
        worst = max(worst, D / n)
    if CONTROL:
        print(f'parallel CONTROL: for every 4 <= n <= {NMAX} the two cuts of m1 strips are found congruent, as they must')
        return
    print(f'parallel: 4 <= n <= {NMAX}: two trapezoids and a hexagon, pairwise non-congruent, areas as stated, defect'
          f' = max(u + v, 2u - v, 2v - u) <= 4x - 1 < 4 sqrt(3) n and < 8n - 2 at every n; largest defect/n {worst:.4f}')

if __name__ == '__main__':
    mode, N = sys.argv[1], int(sys.argv[2])
    {'defect3': run_defect3, 'parallel': run_parallel}[mode](N)
