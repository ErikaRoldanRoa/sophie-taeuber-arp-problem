#!/usr/bin/env python3
"""Independent computation of D_3(n), the least defect of a partition of hex(n) into three pairwise
non-congruent convex polyiamonds. Exact integer arithmetic; shares no code with d3_fast.py.

Pieces are exact lattice polygons in the coordinates (z1, z2), z3 = -z1 - z2, with
hex(n) = {max |z_i| <= n}; the number of unit triangles of a polygon is the absolute value of its
shoelace sum (twice its area in these coordinates). Congruence: the side tuple along the six lattice
directions, whose canonical form is the minimum over the 12 elements of D6 (the six cyclic shifts of
the tuple and of its reversal); it is tested only when two areas are equal.

Configurations, complete by Theorem 1:
  two chords: the chord piece hex(n) & {z_1 >= a}, a in [-(n-1), n-1] (with --full: all six chord
              families, which D6 maps to this one); the rest R is cut by every lattice line z_j = w,
              j = 1, 2, 3, |w| <= n - 1, into two pieces of positive area. Kind: P (two parallel full
              chords), T (the second line meets the first chord inside hex(n): a T-partition),
              N (two non-parallel full chords).
  Y:          every interior apex, both classes; areas by clipping when n <= YCLIP (default 100),
              above by the formulas of Proposition 4.2 (checked against the clipping at every apex
              for n <= YCLIP with --checkF).
With --kinds, every configuration that attains D_3(n) is listed by kind, so the program also tells
which kinds of partition are optimal.
Usage: d3_polygons.py N1 N2 [extra n ...] [--full] [--kinds] [--checkF]
"""
import sys
from math import gcd

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

YCLIP = 100

def clip(poly, h):
    c1, c2, k = h
    out = []
    m = len(poly)
    for i in range(m):
        P, Q = poly[i], poly[(i + 1) % m]
        fP = c1 * P[0] + c2 * P[1] - k
        fQ = c1 * Q[0] + c2 * Q[1] - k
        if fP >= 0:
            out.append(P)
        if (fP > 0 > fQ) or (fP < 0 < fQ):
            n0, n1, den = fP * (Q[0] - P[0]), fP * (Q[1] - P[1]), fP - fQ
            if n0 % den or n1 % den:
                raise AssertionError('intersection off the lattice')
            out.append((P[0] + n0 // den, P[1] + n1 // den))
    return out

def area2(poly):
    if len(poly) < 3:
        return 0
    s = 0
    for i in range(len(poly)):
        (a, b), (c, d) = poly[i], poly[(i + 1) % len(poly)]
        s += a * d - b * c
    return abs(s)

DIRS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]

def side_tuple(poly):
    pts = []
    for p in poly:
        if not pts or pts[-1] != p:
            pts.append(p)
    while len(pts) > 1 and pts[0] == pts[-1]:
        pts.pop()
    s = 0
    for i in range(len(pts)):
        (a, b), (c, d) = pts[i], pts[(i + 1) % len(pts)]
        s += a * d - b * c
    assert s != 0
    if s < 0:
        pts = pts[::-1]
    lens = [0] * 6
    seq = []
    for i in range(len(pts)):
        dx = pts[(i + 1) % len(pts)][0] - pts[i][0]
        dy = pts[(i + 1) % len(pts)][1] - pts[i][1]
        g = gcd(abs(dx), abs(dy))
        u = (dx // g, dy // g)
        if u not in DIRS:
            raise AssertionError(('not a lattice direction', u, pts))
        k = DIRS.index(u)
        lens[k] += g
        if not seq or seq[-1] != k:
            seq.append(k)
    if len(seq) > 1 and seq[0] == seq[-1]:
        seq.pop()
    assert len(seq) == len(set(seq)), ('not convex', pts)
    j = seq.index(min(seq))
    seq = seq[j:] + seq[:j]
    assert seq == sorted(seq), ('directions out of cyclic order', pts)
    t = tuple(lens)
    a, b, c, d, e, f = t
    assert a + b == d + e and b + c == e + f, ('does not close', t)
    return t

def canon(t):
    best = None
    for base in (t, t[::-1]):
        for k in range(6):
            c = base[k:] + base[:k]
            if best is None or c < best:
                best = c
    return best

def hexagon(n):
    return [(n, 0), (0, n), (-n, n), (-n, 0), (0, -n), (n, -n)]

def hp(i, sense, c):
    """z_i >= c (sense +1) or z_i <= c (sense -1) as (c1, c2, k): c1 z1 + c2 z2 >= k"""
    v = {1: (1, 0), 2: (0, 1), 3: (-1, -1)}[i]
    if sense > 0:
        return (v[0], v[1], c)
    return (-v[0], -v[1], -c)

WEDGES = {
    # class A: rays 0, 120, 240 deg; class B: rays 60, 180, 300 deg (sectors listed counterclockwise)
    'A': lambda p, q, r3: [((2, +1, q), (3, -1, r3)), ((3, +1, r3), (1, -1, p)), ((1, +1, p), (2, -1, q))],
    'B': lambda p, q, r3: [((1, -1, p), (2, +1, q)), ((2, -1, q), (3, +1, r3)), ((3, -1, r3), (1, +1, p))],
}

def Fform(n, x, z):
    return 2 * (n - x) * (n + z) - (x * x if x < 0 else 0) - (z * z if z > 0 else 0)

def yareas_formula(n, p, q, cls):
    r = (p, q, -p - q)
    if cls == 'B':
        r = (-p, -q, p + q)
    r1, r2, r3 = r
    return (Fform(n, r2, r3), Fform(n, r3, r1), Fform(n, r1, r2))

def two_chord_configs(n, full):
    H = hexagon(n)
    T = 6 * n * n
    fam = [(i, s) for i in (1, 2, 3) for s in (+1, -1)] if full else [(1, +1)]
    for (i, s) in fam:
        for a in range(-(n - 1), n):
            A = clip(H, hp(i, s, a))
            R = clip(H, hp(i, -s, a))
            aA, aR = area2(A), area2(R)
            assert aA + aR == T and aA > 0 and aR > 0
            for j in (1, 2, 3):
                for w in range(-(n - 1), n):
                    aB = area2(clip(R, hp(j, +1, w)))
                    aC = aR - aB
                    if aB == 0 or aC == 0:
                        continue
                    if j == i:
                        kind = 'P'
                    else:
                        z = [0, 0, 0]
                        z[i - 1] = a
                        z[j - 1] = w
                        z[6 - i - j - 1] = -a - w
                        kind = 'T' if max(abs(x) for x in z) <= n - 1 else 'N'
                    yield (aA, aB, aC), kind, ('C', i, s, a, j, w)

def y_configs(n, checkF=False):
    H = hexagon(n)
    T = 6 * n * n
    for p in range(-(n - 1), n):
        for q in range(-(n - 1), n):
            r3 = -p - q
            if abs(r3) > n - 1:
                continue
            for cls in ('A', 'B'):
                if n <= YCLIP:
                    ar = tuple(area2(clip(clip(H, hp(*h1)), hp(*h2))) for (h1, h2) in WEDGES[cls](p, q, r3))
                    if checkF:
                        fa = yareas_formula(n, p, q, cls)
                        assert sorted(fa) == sorted(ar), (n, p, q, cls, ar, fa)
                else:
                    ar = yareas_formula(n, p, q, cls)
                assert sum(ar) == T
                if min(ar) == 0:
                    continue
                yield ar, 'Y', ('Y', cls, p, q)

def polys(n, descr):
    H = hexagon(n)
    if descr[0] == 'C':
        _, i, s, a, j, w = descr
        A = clip(H, hp(i, s, a))
        R = clip(H, hp(i, -s, a))
        return [A, clip(R, hp(j, +1, w)), clip(R, hp(j, -1, w))]
    _, cls, p, q = descr
    return [clip(clip(H, hp(*h1)), hp(*h2)) for (h1, h2) in WEDGES[cls](p, q, -p - q)]

def noncongruent(n, descr, areas):
    if len(set(areas)) == 3:
        return True
    P = polys(n, descr)
    ar = [area2(x) for x in P]
    assert sorted(ar) == sorted(areas), (n, descr, ar, areas)
    ts = [side_tuple(x) for x in P]
    for t, a2 in zip(ts, ar):
        a, b, c, d, e, f = t
        assert 2 * (a + b) * (c + d) - a * a - d * d == a2
    return len({canon(t) for t in ts}) == 3

def D3(n, full=False, kinds=False, checkF=False):
    best = None
    ncf = 0
    gens = [two_chord_configs(n, full), y_configs(n, checkF)]
    for g in gens:
        for areas, kind, descr in g:
            ncf += 1
            d = max(areas) - min(areas)
            if best is None or d < best:
                if noncongruent(n, descr, areas):
                    best = d
    att = []
    if kinds:
        for g in (two_chord_configs(n, full), y_configs(n)):
            for areas, kind, descr in g:
                d = max(areas) - min(areas)
                if d == best and noncongruent(n, descr, areas):
                    att.append((kind, descr, tuple(sorted(areas))))
    return best, att, ncf

if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    full = '--full' in sys.argv
    kinds = '--kinds' in sys.argv
    checkF = '--checkF' in sys.argv
    ns = list(range(int(args[0]), int(args[1]) + 1)) + [int(x) for x in args[2:]]
    for n in ns:
        b, att, ncf = D3(n, full, kinds, checkF)
        line = f'n={n} D3={b} configs={ncf}'
        if kinds:
            ks = sorted({k for k, _, _ in att})
            line += f' kinds_attaining={ks} n_attaining={len(att)}'
            if n in (24, 95) or 'T' not in ks:
                line += ' ' + str(att[:8])
        print(line, flush=True)
