#!/usr/bin/env python3
"""All partitions of hex(n) into exactly three convex polyiamonds, from the definitions.

    python3 three_pieces.py N [N ...]

Cells: integer triples m with m1 + m2 + m3 in {-1, -2}, -n <= m_i <= n - 1 (the unit triangle
{m_i <= z_i <= m_i + 1} of the plane z1 + z2 + z3 = 0). A convex polyiamond is the set of
cells of a coordinate box {l_i <= m_i < h_i}; the program lists every box, keeps the distinct
non-empty cell sets, and enumerates every triple of them that partitions hex(n).

It then classifies each partition:
  (i)  two chords: one piece is hex(n) cut by a half-plane {z_i <= c} or {z_i >= c};
  (ii) Y: the pieces are the three 120-degree wedges at an interior lattice point y,
       {z_i >= y_i, z_j <= y_j} cyclically, cut by the hexagon;
and reports any partition that is of neither form (Theorem 1 says there is none).
For the partitions into pairwise non-congruent pieces it prints the smallest defect overall
and the smallest defect among the Y partitions, with all the witnesses of each.
"""
import itertools
import json
import sys

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

PERMS = list(itertools.permutations(range(3)))


def cells_of_hex(n):
    out = []
    for a in range(-n, n):
        for b in range(-n, n):
            for s in (-1, -2):
                c = s - a - b
                if -n <= c <= n - 1:
                    out.append((a, b, c))
    return sorted(out)


def canon(cells):
    """Congruence class of a set of cells: minimum over the 12 isometries, translated."""
    best = None
    for p in PERMS:
        for e in (1, -1):
            img = []
            for m in cells:
                q = (m[p[0]], m[p[1]], m[p[2]])
                if e == -1:
                    q = (-q[0] - 1, -q[1] - 1, -q[2] - 1)
                img.append(q)
            t0 = min(q[0] for q in img)
            t1 = min(q[1] for q in img)
            img = tuple(sorted((q[0] - t0, q[1] - t1, q[2] + t0 + t1) for q in img))
            if best is None or img < best:
                best = img
    return best


def run(n, dump=None):
    cells = cells_of_hex(n)
    assert len(cells) == 6 * n * n
    idx = {m: i for i, m in enumerate(cells)}
    full = (1 << len(cells)) - 1
    # every convex polyiamond inside hex(n): the distinct non-empty boxes
    pieces = {}
    rng = range(-n, n + 1)
    for l0 in rng:
        for h0 in range(l0 + 1, n + 1):
            c0 = [m for m in cells if l0 <= m[0] < h0]
            for l1 in rng:
                for h1 in range(l1 + 1, n + 1):
                    c1 = [m for m in c0 if l1 <= m[1] < h1]
                    if not c1:
                        continue
                    for l2 in rng:
                        for h2 in range(l2 + 1, n + 1):
                            mask = 0
                            for m in c1:
                                if l2 <= m[2] < h2:
                                    mask |= 1 << idx[m]
                            if mask and mask not in pieces:
                                pieces[mask] = None
    masks = list(pieces)
    by_cell = [[] for _ in cells]
    for mk in masks:
        low = (mk & -mk).bit_length() - 1
        by_cell[low].append(mk)          # pieces whose lowest cell is this one
    # all partitions into exactly three pieces: A has the lowest cell, B the lowest free one
    parts = set()
    for A in by_cell[0]:
        rest = full & ~A
        if not rest:
            continue
        low = (rest & -rest).bit_length() - 1
        for B in by_cell[low]:
            if B & A:
                continue
            C = rest & ~B
            if C and C in pieces:
                parts.add(frozenset((A, B, C)))
    # the two forms, built directly
    def mask_of(pred):
        mk = 0
        for m in cells:
            if pred(m):
                mk |= 1 << idx[m]
        return mk
    chord_pieces = set()
    for i in range(3):
        for c in range(-n + 1, n):
            chord_pieces.add(mask_of(lambda m: m[i] < c))     # z_i <= c
            chord_pieces.add(mask_of(lambda m: m[i] >= c))    # z_i >= c
    ys = {}
    for y0 in range(-n + 1, n):
        for y1 in range(-n + 1, n):
            y = (y0, y1, -y0 - y1)
            if abs(y[2]) >= n:
                continue
            for cyc in ((0, 2, 1), (0, 1, 2)):    # the two orientations of the Y
                i, j, k = cyc
                # wedges {z_i >= y_i, z_j <= y_j}, {z_j >= y_j, z_k <= y_k}, {z_k >= y_k, z_i <= y_i}
                W = [mask_of(lambda m, a=a, b=b: m[a] >= y[a] and m[b] < y[b])
                     for a, b in ((i, j), (j, k), (k, i))]
                assert W[0] | W[1] | W[2] == full and not (W[0] & W[1]) and not (W[1] & W[2]) and not (W[0] & W[2])
                if all(W) and all(w in pieces for w in W):
                    ys[frozenset(W)] = (y, cyc)
    n_chord = n_y = n_both = 0
    neither = []
    for P in parts:
        is_chord = any(p in chord_pieces for p in P)
        is_y = P in ys
        n_chord += is_chord and not is_y
        n_y += is_y and not is_chord
        n_both += is_chord and is_y
        if not is_chord and not is_y:
            neither.append(P)
    assert all(P in parts for P in ys), 'a Y that is not a partition into three pieces'
    print(f'hex({n}): {len(masks)} convex polyiamonds inside; {len(parts)} partitions into three: '
          f'{n_chord} two-chord only, {n_y} Y only, {n_both} of both forms, {len(neither)} of neither')
    assert not neither and n_both == 0, (n, len(neither), n_both)

    def cellset(mk):
        return [cells[i] for i in range(len(cells)) if mk >> i & 1]

    # pairwise non-congruent ones
    best = {}
    for P in parts:
        cs = [cellset(mk) for mk in P]
        keys = {canon(c) for c in cs}
        if len(keys) < 3:
            continue
        areas = sorted(len(c) for c in cs)
        d = areas[-1] - areas[0]
        kind = 'Y' if P in ys else 'chords'
        best.setdefault(kind, []).append((d, areas, P))
    for kind in ('chords', 'Y'):
        lst = sorted(best.get(kind, []), key=lambda t: (t[0], t[1]))
        if not lst:
            print(f'   {kind}: no partition into pairwise non-congruent pieces')
            continue
        d0 = lst[0][0]
        w = [t for t in lst if t[0] == d0]
        print(f'   {kind}: {len(lst)} with pairwise non-congruent pieces; smallest defect {d0}, '
              f'{len(w)} partitions as placed, areas {sorted(set(tuple(t[1]) for t in w))}')
        assert d0 > 0, (n, kind, d0)
        if dump:
            for q, t in enumerate(w):
                info = {'n': n, 'form': kind, 'defect': t[0], 'areas': t[1],
                        'pieces': [cellset(mk) for mk in sorted(t[2])]}
                if kind == 'Y':
                    info['apex'], info['orientation'] = ys[t[2]]
                json.dump(info, open(f'{dump}/hex{n}_{kind}_{q}.json', 'w'))
    return parts, ys


if __name__ == '__main__':
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    dump = None
    for a in sys.argv[1:]:
        if a.startswith('--dump='):
            dump = a.split('=', 1)[1]
    for a in args:
        run(int(a), dump)
