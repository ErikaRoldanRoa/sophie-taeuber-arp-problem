#!/usr/bin/env python3
"""The two cuts of Proposition 6.1 for every integer x with n < x < 2n and 4 | x - n,
built cell by cell from the definitions.

Cells of hex(n): integer triples m with m1 + m2 + m3 in {-1, -2} and -n <= m_i <= n - 1; the cell is the unit
triangle {m_i <= z_i <= m_i + 1} of the plane z1 + z2 + z3 = 0 (up when the sum is -1, down when -2). With
alpha = 2n - x and beta = (x - n)/4 the three pieces are
    P0 = cells with m2 >= alpha,  P1 = cells with m2 <= alpha - 1 and m1 >= beta,
    P2 = cells with m2 <= alpha - 1 and m1 <= beta - 1.
Checked for each (n, x): they partition the cells of hex(n); their areas are 2n^2 + e, 2n^2 - e/2, 2n^2 - e/2 with
e = x^2 - 3n^2; each is convex (its cells are exactly those of the intersection of hex(n) with its half-planes, and
the union of its triangles equals the convex hull: checked by comparing the number of cells with the area of the
convex hull of its vertices); and no two are congruent (canonical forms of the cell sets under the 12 lattice
symmetries and translations). Writes nothing; prints one line per n and a summary.
    python3 two_cuts_cells.py NMAX"""
import sys
from fractions import Fraction

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

def cells(n):
    out = []
    for m1 in range(-n, n):
        for m2 in range(-n, n):
            for s in (-1, -2):
                m3 = s - m1 - m2
                if -n <= m3 <= n - 1:
                    out.append((m1, m2, m3))
    return out

def vertices(m):
    s = sum(m)
    if s == -1:   # up: one coordinate raised
        return [(m[0] + 1, m[1], m[2]), (m[0], m[1] + 1, m[2]), (m[0], m[1], m[2] + 1)]
    return [(m[0] + 1, m[1] + 1, m[2]), (m[0] + 1, m[1], m[2] + 1), (m[0], m[1] + 1, m[2] + 1)]

def cart(z):      # P = z1 u + z2 v, u = (1, 0), v = (1/2, sqrt3/2); use (2x, 2y/sqrt3) to stay in integers
    return (2 * z[0] + z[1], z[1])

def hull_area2(points):
    """twice the Euclidean area in the scaled coordinates (2x, 2y/sqrt3), via the monotone chain hull"""
    pts = sorted(set(points))
    def cross(o, a, b):
        return (a[0] - o[0]) * (b[1] - o[1]) - (a[1] - o[1]) * (b[0] - o[0])
    lower, upper = [], []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    h = lower[:-1] + upper[:-1]
    a = 0
    for i in range(len(h)):
        a += h[i][0] * h[(i + 1) % len(h)][1] - h[(i + 1) % len(h)][0] * h[i][1]
    return abs(a)

# twice the scaled area of one unit triangle: vertices (0,0),(2,0),(1,1) in scaled coordinates -> area2 = 2
TRI_AREA2 = 2

def canon(cellset):
    """canonical form under the 12 symmetries (permutations of z, with or without negation) and translations"""
    best = None
    perms = [(0, 1, 2), (1, 2, 0), (2, 0, 1), (0, 2, 1), (2, 1, 0), (1, 0, 2)]
    for p in perms:
        for sgn in (1, -1):
            # map each cell to the set of its three vertices, transformed
            tris = []
            for m in cellset:
                vs = tuple(sorted(tuple(sgn * v[p[k]] for k in range(3)) for v in vertices(m)))
                tris.append(vs)
            mn = min(min(v) for v in tris)
            # translate by the smallest vertex (a lattice point: vertices are integer triples with sum 0)
            key = tuple(sorted(tuple(tuple(v[k] - mn[k] for k in range(3)) for v in t) for t in tris))
            if best is None or key < best:
                best = key
    return best

def main():
    NMAX = int(sys.argv[1])
    total = 0
    for n in range(2, NMAX + 1):
        C = cells(n)
        assert len(C) == 6 * n * n
        hexset = set(C)
        cnt = 0
        for x in range(n + 1, 2 * n):
            if (x - n) % 4:
                continue
            a, b = 2 * n - x, (x - n) // 4
            e = x * x - 3 * n * n
            P0 = [m for m in C if m[1] >= a]
            P1 = [m for m in C if m[1] <= a - 1 and m[0] >= b]
            P2 = [m for m in C if m[1] <= a - 1 and m[0] <= b - 1]
            assert len(P0) + len(P1) + len(P2) == len(C) and set(P0) | set(P1) | set(P2) == hexset, (n, x)
            assert (len(P0), len(P1), len(P2)) == (2 * n * n + e, 2 * n * n - e // 2, 2 * n * n - e // 2), (n, x, len(P0), len(P1), len(P2), e)
            for P in (P0, P1, P2):
                pts = [cart(v) for m in P for v in vertices(m)]
                assert hull_area2(pts) == TRI_AREA2 * len(P), ('not convex', n, x)
            c0, c1, c2 = canon(P0), canon(P1), canon(P2)
            assert c0 != c1 and c0 != c2 and c1 != c2, ('congruent pieces', n, x)
            cnt += 1
        total += cnt
        print(f'n={n}: {cnt} values of x checked', flush=True)
    print(f'ALL OK: {total} pairs (n, x), 2 <= n <= {NMAX}: partition, areas (2n^2+e, 2n^2-e/2, 2n^2-e/2), '
          f'convex pieces, pairwise non-congruent')

if __name__ == '__main__':
    main()
