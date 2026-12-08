#!/usr/bin/env python3
"""The converse of Proposition 6.2, tested without the solver (shares no code with d3_fast.py).

For every n <= NMAX, every partition of hex(n) into three pieces by two chords is built as exact polygons, congruence
ignored: crossing (a second chord ending at an interior point of a first, full chord) and non-crossing (two full
chords). Up to the symmetries of the hexagon the first chord's piece is hex(n) cut by z1 >= a; every second line, in
both other directions and at every offset, is taken. Checked for each n:
  (1) the smallest defect D over these partitions is at most B = ceil(3/2 delta_min(n)) exactly when delta_min(n) is
      attained at an x with n < x < 2n and 4 | x - n, and then D = (3/2) delta_min(n);
  (2) the steps of the proof: a chord piece of m <= n - 1 strips has |e| >= delta_min(n); for a crossing second cut on
      z3 = w after the chord z1 = alpha (alpha >= 1), 2 delta + e = sigma (x - n - 4w) if w >= 0, and delta >= 4n if
      w < 0 (delta: the deviation of the piece z1 <= alpha, z3 >= w; sigma = 3n - x; x = 2n - alpha).
Coordinates (z1, z2), z3 = -z1 - z2; hex(n) = {|z1|, |z2|, |z3| <= n}; a polygon's number of unit triangles is twice
its area in these coordinates. Writes nothing.
Negative control: with --control the criterion is taken with 4 | x - n + 2 instead, and the run must find exceptions
(a check that cannot fail checks nothing).
    python3 converse_cuts.py NMAX [--control]"""
import sys, math

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

def clip(poly, h):
    """poly: lattice points, in order; h = (c1, c2, k): keep c1 z1 + c2 z2 >= k."""
    c1, c2, k = h
    out = []
    m = len(poly)
    for i in range(m):
        P, Q = poly[i], poly[(i + 1) % m]
        fP, fQ = c1 * P[0] + c2 * P[1] - k, c1 * Q[0] + c2 * Q[1] - k
        if fP >= 0:
            out.append(P)
        if (fP > 0 and fQ < 0) or (fP < 0 and fQ > 0):
            num0, num1, den = fP * (Q[0] - P[0]), fP * (Q[1] - P[1]), fP - fQ
            assert num0 % den == 0 and num1 % den == 0, 'intersection off the lattice'
            out.append((P[0] + num0 // den, P[1] + num1 // den))
    return out

def cells(poly):
    if len(poly) < 3:
        return 0
    s = 0
    for i in range(len(poly)):
        (a, b), (c, d) = poly[i], poly[(i + 1) % len(poly)]
        s += a * d - b * c
    return abs(s)

def hexagon(n):
    return [(n, 0), (0, n), (-n, n), (-n, 0), (0, -n), (n, -n)]

def halfplanes(n):
    """Every lattice half-plane whose line meets the interior of hex(n): z_i >= c and z_i <= c, |c| <= n - 1."""
    H = []
    for c in range(-(n - 1), n):
        H += [(1, 0, c), (-1, 0, -c), (0, 1, c), (0, -1, -c), (-1, -1, c), (1, 1, -c)]
    return H

def main():
    NMAX = int(sys.argv[1])
    shift = 2 if '--control' in sys.argv else 0
    bad, agree, nconf = [], 0, 0
    for n in range(2, NMAX + 1):
        hx = hexagon(n)
        T = 6 * n * n
        assert cells(hx) == T
        xs = list(range(n + 1, 2 * n))
        dmin = min(abs(x * x - 3 * n * n) for x in xs)
        B = math.ceil(1.5 * dmin)
        crit = any(abs(x * x - 3 * n * n) == dmin and (x - n + shift) % 4 == 0 for x in xs)
        best = None
        # step: chord pieces of m <= n - 1 strips (z1 >= a, 1 <= a <= n - 1) have |e| >= delta_min
        for a in range(1, n):
            e = cells(clip(hx, (1, 0, a))) - 2 * n * n
            assert abs(e) >= dmin and e == (2 * n - a) ** 2 - 3 * n * n, (n, a, e)
        # crossing: first chord z1 = a, its piece z1 >= a; second line z3 = w or z2 = w, on the side z1 <= a
        for a in range(-(n - 1), n):
            P1 = cells(clip(hx, (1, 0, a)))
            side = clip(hx, (-1, 0, -a))
            for w in range(-(n - 1), n):
                for lo, kind in (((-1, -1, w), 'z3'), ((0, 1, w), 'z2')):
                    z2v = -a - w if kind == 'z3' else w
                    z3v = w if kind == 'z3' else -a - w
                    if max(abs(a), abs(z2v), abs(z3v)) > n - 1:
                        continue                                   # the crossing vertex must be interior
                    P2 = cells(clip(side, lo))
                    P3 = T - P1 - P2
                    assert P2 > 0 and P3 > 0
                    d = max(P1, P2, P3) - min(P1, P2, P3)
                    nconf += 1
                    best = d if best is None else min(best, d)
                    if kind == 'z3' and a >= 1:                    # the proof's identities
                        x, sigma = 2 * n - a, n + a
                        e, delta = P1 - 2 * n * n, P2 - 2 * n * n
                        if w >= 0:
                            assert 2 * delta + e == sigma * (x - n - 4 * w), (n, a, w)
                        else:
                            assert delta >= 4 * n, (n, a, w, delta)
        # non-crossing: two full chords with interior-disjoint pieces, the first z1 >= a
        H = halfplanes(n)
        area = {h: cells(clip(hx, h)) for h in H}
        for a in range(-(n - 1), n):
            h1 = (1, 0, a)
            A = area[h1]
            for h2 in H:
                Bc = area[h2]
                if cells(clip(clip(hx, h1), h2)) != 0:
                    continue
                M = T - A - Bc
                if M <= 0:
                    continue
                d = max(A, Bc, M) - min(A, Bc, M)
                nconf += 1
                best = min(best, d)
        reach = best <= B
        if reach != crit or (crit and 2 * best != 3 * dmin):
            bad.append((n, best, B, crit))
        else:
            agree += 1
    print(f'{nconf} two-chord partitions, 2 <= n <= {NMAX}, congruence ignored; proof steps checked at each')
    print(f'n where the smallest two-chord defect reaches ceil(3/2 delta_min) exactly when delta_min is attained at an'
          f' x with 4 | x - n, and then equals (3/2) delta_min: {agree} of {NMAX - 1}')
    if shift:
        print(f'CONTROL (criterion shifted by 2): {len(bad)} exceptions, the first {bad[:3]}')
        assert bad, 'the control found no exception'
        return
    print('exceptions (must be empty):', bad)
    assert not bad

if __name__ == '__main__':
    main()
