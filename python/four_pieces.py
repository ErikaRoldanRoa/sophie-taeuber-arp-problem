#!/usr/bin/env python3
"""All partitions of hex(n) into exactly four convex polyiamonds, from the definitions, sorted
by the four forms of the four-piece theorem. Floating-point arithmetic (sqrt(3) and atan2) is
used only to order the six unit triangles around each lattice vertex by centroid angle, which is
safe because those six angles are -150, -90, -30, 30, 90 and 150 degrees, 60 degrees apart and
30 degrees from the branch cut of atan2.

    python3 four_pieces.py N [N ...]          census for each N
    python3 four_pieces.py --figure 4         also write partitions/four_forms_hex4.json

Cells: integer triples m with m1 + m2 + m3 in {-1, -2}, -n <= m_i <= n - 1 (the unit triangle
{m_i <= z_i <= m_i + 1} of the plane z1 + z2 + z3 = 0). A convex polyiamond is the set of cells
of a coordinate box {l_i <= m_i < h_i}; the program lists every box, keeps the distinct
non-empty cell sets, and enumerates every set of four of them that partitions hex(n) (exact
cover, always covering the lowest uncovered cell, so each partition is found once).

For each partition it reads the network at the lattice vertices: the pieces around each
interior lattice vertex (in cyclic order, from its six cells), the junctions where at
least three pieces meet, Y-junctions (angles 120, 120, 120) and T-junctions (180, 120, 60), the
number B of network ends on the boundary, and whether some lattice line z_i = c is interface
along its whole length inside the hexagon (a chord in the network). It then checks the angle
count B + sum(deg - 2) = 6 and sorts the partition into the forms of the paper
  chord     (i) a chord in the network;
  two-Y     (ii) exactly two junctions, both Y, the segment between them in the network;
  Y-T       (iii) exactly two junctions, a Y-junction y and a T-junction t, the segment yt in
            the network and the straight angle of t along the line yt;
  pinwheel  (iv) exactly three junctions, all T, one piece the lattice triangle with these
            corners, each side of it the straight line of exactly one of its two ends;
and reports any partition of none of these forms (the theorem says there is none).
With --figure it writes, for each form, the partition into pairwise non-congruent pieces of
smallest defect (first in a fixed order), for the figure of the four forms.
"""
import itertools
import json
import math
import os
import sys
from collections import Counter

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

PERMS = list(itertools.permutations(range(3)))
HERE = os.path.dirname(os.path.abspath(__file__))


def cells_of_hex(n):
    return sorted((a, b, s - a - b) for a in range(-n, n) for b in range(-n, n) for s in (-1, -2)
                  if -n <= s - a - b <= n - 1)


def corners(m):
    a, b, c = m
    if a + b + c == -1:
        return [(a + 1, b, c), (a, b + 1, c), (a, b, c + 1)]
    return [(a, b + 1, c + 1), (a + 1, b, c + 1), (a + 1, b + 1, c)]


def canon(cells):
    best = None
    for p in PERMS:
        for e in (1, -1):
            img = [(m[p[0]], m[p[1]], m[p[2]]) for m in cells]
            if e == -1:
                img = [(-q[0] - 1, -q[1] - 1, -q[2] - 1) for q in img]
            t0, t1 = min(q[0] for q in img), min(q[1] for q in img)
            img = tuple(sorted((q[0] - t0, q[1] - t1, q[2] + t0 + t1) for q in img))
            if best is None or img < best:
                best = img
    return best


def cart(v):
    return v[0] + v[1] / 2, math.sqrt(3) / 2 * v[1]


class Hex:
    def __init__(self, n):
        self.n = n
        self.cells = cells_of_hex(n)
        assert len(self.cells) == 6 * n * n
        self.index = {m: i for i, m in enumerate(self.cells)}
        # the six cells around each lattice vertex, in counter-clockwise order
        around = {}
        for m in self.cells:
            for v in corners(m):
                around.setdefault(v, []).append(m)
        self.around = {}
        for v, ms in around.items():
            vx, vy = cart(v)

            def ang(m):
                cx = sum(cart(q)[0] for q in corners(m)) / 3
                cy = sum(cart(q)[1] for q in corners(m)) / 3
                return math.atan2(cy - vy, cx - vx)
            self.around[v] = sorted(ms, key=ang)
        self.interior = [v for v in self.around if max(map(abs, v)) <= n - 1]
        self.boundary = [v for v in self.around if max(map(abs, v)) == n]
        for v in self.interior:
            assert len(self.around[v]) == 6
        # lattice edges inside hex(n) with the two cells beside them, per lattice line
        edge_cells = {}
        for m in self.cells:
            cs = corners(m)
            for i in range(3):
                for j in range(i + 1, 3):
                    edge_cells.setdefault(frozenset((cs[i], cs[j])), []).append(m)
        self.lines = {}
        for e, ms in edge_cells.items():
            p, q = tuple(e)
            for i in range(3):
                if p[i] == q[i] and len(ms) == 2:
                    self.lines.setdefault((i, p[i]), []).append((p, q, ms[0], ms[1]))
        self.boxes = self._boxes()

    def _boxes(self):
        n = self.n
        seen = {}
        r = range(-n, n + 1)
        for l0 in r:
            for h0 in range(l0 + 1, n + 1):
                for l1 in r:
                    for h1 in range(l1 + 1, n + 1):
                        for l2 in r:
                            for h2 in range(l2 + 1, n + 1):
                                cs = [m for m in self.cells if l0 <= m[0] < h0 and l1 <= m[1] < h1
                                      and l2 <= m[2] < h2]
                                if cs:
                                    mask = 0
                                    for m in cs:
                                        mask |= 1 << self.index[m]
                                    seen[mask] = cs
        return seen

    def partitions(self, r):
        full = (1 << len(self.cells)) - 1
        by_low = {}
        for mask in self.boxes:
            low = (mask & -mask).bit_length() - 1
            by_low.setdefault(low, []).append(mask)
        out = []

        def rec(covered, chosen):
            if covered == full:
                if len(chosen) == r:
                    out.append(list(chosen))
                return
            if len(chosen) == r:
                return
            free = ~covered & full
            low = (free & -free).bit_length() - 1
            for mask in by_low.get(low, ()):
                if mask & covered == 0 and (len(chosen) < r - 1 or mask | covered == full):
                    chosen.append(mask)
                    rec(covered | mask, chosen)
                    chosen.pop()
        rec(0, [])
        return [[self.boxes[m] for m in p] for p in out]


def runs(owners):
    """Cyclic runs of equal owners around a vertex: [(owner, length), ...]."""
    k = 0
    while owners[k] == owners[k - 1] and k < len(owners) - 1:
        k += 1
    rot = owners[k:] + owners[:k]
    out = []
    for o in rot:
        if out and out[-1][0] == o:
            out[-1][1] += 1
        else:
            out.append([o, 1])
    return [tuple(x) for x in out]


def classify(H, pieces):
    n = H.n
    owner = {}
    for k, p in enumerate(pieces):
        for m in p:
            owner[m] = k
    # vertices of the network
    verts = {}
    for v in H.interior:
        rs = runs([owner[m] for m in H.around[v]])
        if len(rs) >= 3:
            lengths = [L for _, L in rs]
            kind = 'Y' if lengths == [2, 2, 2] else 'T' if sorted(lengths) == [1, 2, 3] else f'D{len(rs)}'
            verts[v] = (kind, len(rs))
    B = 0
    for v in H.boundary:
        B += len({owner[m] for m in H.around[v]}) - 1
    assert B + sum(d - 2 for _, d in verts.values()) == 2 * len(pieces) - 2, (B, verts)

    def interface(e):
        return owner[e[2]] != owner[e[3]]

    def line_in_network(i, c):
        return all(interface(e) for e in H.lines[(i, c)])

    def segment_in_network(u, w):
        same = [i for i in range(3) if u[i] == w[i]]
        if len(same) != 1:
            return False
        i = same[0]
        j = (i + 1) % 3
        lo, hi = sorted((u[j], w[j]))
        es = [e for e in H.lines[(i, u[i])] if lo <= min(e[0][j], e[1][j]) and max(e[0][j], e[1][j]) <= hi]
        assert len(es) == hi - lo
        return all(interface(e) for e in es)

    def straight(v):
        """The index i of the straight line z_i = v_i of a T-vertex (one side all one piece)."""
        out = []
        for i in range(3):
            up = {owner[m] for m in H.around[v] if m[i] >= v[i]}
            dn = {owner[m] for m in H.around[v] if m[i] < v[i]}
            if len(up) == 1 or len(dn) == 1:
                out.append(i)
        assert len(out) == 1, (v, out)
        return out[0]

    if any(line_in_network(i, c) for i in range(3) for c in range(-n + 1, n)):
        return 'chord', B
    kinds = sorted(k for k, _ in verts.values())
    vs = list(verts)
    if kinds == ['Y', 'Y'] and segment_in_network(vs[0], vs[1]):
        return 'two-Y', B
    if kinds == ['T', 'Y']:
        t = [v for v in vs if verts[v][0] == 'T'][0]
        y = [v for v in vs if verts[v][0] == 'Y'][0]
        if segment_in_network(y, t) and t[straight(t)] == y[straight(t)]:
            return 'Y-T', B
    if kinds == ['T', 'T', 'T']:
        tri = None
        for p in pieces:
            lo = [min(m[i] for m in p) for i in range(3)]
            hi = [max(m[i] for m in p) + 1 for i in range(3)]
            cor = {v for v in vs}
            # a lattice triangle: its corners are the three vertices
            pts = {c for m in p for c in corners(m)}
            if cor <= pts and len(p) == side_sq(cor):
                tri = p
        if tri is not None:
            sides = {}
            ok = True
            for v in vs:
                i = straight(v)
                ends = [w for w in vs if w != v and w[i] == v[i]]
                if len(ends) != 1 or not segment_in_network(v, ends[0]):
                    ok = False
                    break
                sides.setdefault(frozenset((v, ends[0])), []).append(v)
            if ok and len(sides) == 3 and all(len(x) == 1 for x in sides.values()):
                return 'pinwheel', B
    return 'OTHER:' + ','.join(kinds), B


def side_sq(cor):
    """Area of the lattice triangle with these three corners (side s: s^2 cells), else -1."""
    cor = list(cor)
    if len(cor) != 3:
        return -1
    d = [max(abs(cor[a][i] - cor[b][i]) for i in range(3)) for a, b in ((0, 1), (1, 2), (0, 2))]
    if len(set(d)) != 1:
        return -1
    return d[0] * d[0]


def main():
    args = sys.argv[1:]
    fig = '--figure' in args
    ns = [int(a) for a in args if a != '--figure']
    for n in ns:
        H = Hex(n)
        parts = H.partitions(4)
        counts = Counter()
        equal = Counter()
        perfect = 0
        best = {}
        for p in parts:
            form, B = classify(H, p)
            counts[form] += 1
            if len({len(q) for q in p}) == 1:
                equal[form] += 1
                if len({canon(q) for q in p}) == 4:
                    perfect += 1
            if fig and not form.startswith('OTHER'):
                areas = sorted(len(q) for q in p)
                if len({canon(q) for q in p}) == 4:
                    key = (areas[-1] - areas[0], areas, sorted(sorted(q) for q in p))
                    if form not in best or key < best[form][0]:
                        best[form] = (key, p)
        print(f'n={n}: {len(H.boxes)} distinct convex pieces; {len(parts)} partitions into four; '
              f'forms {dict(sorted(counts.items()))}; four equal areas {dict(sorted(equal.items()))}, '
              f'of which pairwise non-congruent {perfect}', flush=True)
        assert set(counts) <= {'chord', 'two-Y', 'Y-T', 'pinwheel'}, (n, counts)
        assert perfect == 0, (n, perfect)
        if fig:
            out = {'n': n, 'forms': {}}
            for form in ('chord', 'two-Y', 'Y-T', 'pinwheel'):
                key, p = best[form]
                out['forms'][form] = {'defect': key[0], 'pieces': [sorted(q) for q in p]}
                print(f'  {form}: areas {key[1]}, defect {key[0]}')
            path = os.path.join(HERE, 'partitions', f'four_forms_hex{n}.json')
            json.dump(out, open(path, 'w'), indent=1)
            print('  wrote', os.path.relpath(path, HERE))


if __name__ == '__main__':
    main()
