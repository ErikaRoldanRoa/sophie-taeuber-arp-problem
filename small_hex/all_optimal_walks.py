#!/usr/bin/env python3
"""Second, independent count of the optimal partitions of hex(n), n = 1..5.

    python3 all_optimal_walks.py [NMAX]

It checks what small_hex_boxes.py --all reports (the number of partitions that attain the
minimum defect, up to the 12 symmetries of the hexagon, and their sets of pieces) on the
geometry of independent/side5_indep.py, with which small_hex_boxes.py shares nothing: pieces
from closed lattice walks, rasterised by a centroid test, their own convexity test on the
boundary loop, their own canonical form on cells. Only the search loop below is new: every
exact cover of every area window (minimum-remaining-values branching on sets), where
side5_indep.py stops at the first cover.

It also prints the number of convex polyiamonds placed inside hex(n) (every position of every
orientation of every piece), which small_hex_boxes.py obtains as its number of tight boxes.
"""
import os
import sys
import time
from collections import defaultdict

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'independent'))
import side5_indep as W                                   # noqa: E402

if not __debug__:
    raise SystemExit('run without -O: the checks of this program are assert statements')


def all_covers(rows, board):
    total = len(board)
    cell_rows = defaultdict(list)
    shape_rows = defaultdict(list)
    for idx, (sk, cov) in enumerate(rows):
        for c in cov:
            cell_rows[c].append(idx)
        shape_rows[sk].append(idx)
    board_list = sorted(board)
    conflict = {}
    for idx, (sk, cov) in enumerate(rows):
        s = set(shape_rows[sk])
        for c in cov:
            s.update(cell_rows[c])
        conflict[idx] = frozenset(s)
    out = []

    def rec(available, covered, chosen):
        if len(covered) == total:
            out.append(tuple(chosen))
            return
        best = None
        for c in board_list:
            if c in covered:
                continue
            cand = [r for r in cell_rows[c] if r in available]
            if not cand:
                return
            if best is None or len(cand) < len(best):
                best = cand
                if len(cand) == 1:
                    break
        for r in best:
            rec(available - conflict[r], covered | rows[r][1], chosen + [r])

    rec(frozenset(range(len(rows))), frozenset(), [])
    return out


def hexagon_symmetries(n):
    """The 12 symmetries of the hexagon, as maps on cells: its centre is the lattice point
    (n, n) in the coordinates of side5_indep.py."""
    maps = []
    for f in (0, 1):
        for r in range(6):
            def g(cell, f=f, r=r):
                vs = [W.apply((a - n, b - n), f, r) for a, b in W.tri_verts(*cell)]
                return W.identify(sorted((a + n, b + n) for a, b in vs))
            maps.append(g)
    return maps


def run(n, shapes):
    t0 = time.time()
    board = W.hex_cells(n)
    total = len(board)
    assert total == 6 * n * n
    bbox = (min(c[0] for c in board), max(c[0] for c in board),
            min(c[1] for c in board), max(c[1] for c in board))
    fit, place = {}, {}
    for area in sorted(shapes):
        if area >= total:
            continue
        for sk in shapes[area]:
            ps = W.placements_of(sk, board, bbox)
            if ps:
                fit.setdefault(area, []).append(sk)
                place[sk] = ps
    fit_count = {a: len(v) for a, v in fit.items()}
    print(f'hex({n}): {sum(fit_count.values())} congruence classes fit; '
          f'{sum(len(p) for p in place.values())} convex polyiamonds placed inside', flush=True)
    for defect in range(0, total):
        found = set()
        for m in range(1, total):
            win = list(range(m, m + defect + 1))
            caps = [fit_count.get(a, 0) for a in win]
            if not W.area_sum_possible(total, win, caps):
                continue
            rows = [(sk, cov) for a in win for sk in fit.get(a, []) for cov in place[sk]]
            for sol in all_covers(rows, board):
                covs = [rows[r][1] for r in sol]
                sizes = [len(c) for c in covs]
                if min(sizes) == m:
                    assert len({rows[r][0] for r in sol}) == len(sol) >= 2
                    assert all(W.is_convex(c) for c in covs)
                    assert max(sizes) - min(sizes) == defect
                    found.add(frozenset(covs))
        if found:
            break
    maps = hexagon_symmetries(n)
    seen, reps = set(), []
    for part in found:
        if part in seen:
            continue
        orbit = {frozenset(frozenset(g(c) for c in piece) for piece in part) for g in maps}
        assert orbit <= found
        seen |= orbit
        reps.append(part)
    sets = defaultdict(list)
    for part in reps:
        sets[frozenset(W.canon(p) for p in part)].append(part)
    print(f'  minimum defect {defect}: {len(found)} partitions as placed, {len(reps)} up to the '
          f'symmetries of the hexagon, {len(sets)} different sets of pieces '
          f'({time.time() - t0:.1f}s)')
    for key, parts in sorted(sets.items(), key=lambda kv: (sorted(len(s) for s in kv[0]), len(kv[1]))):
        print(f'    {len(key)} pieces, areas {sorted(len(s) for s in key)}, '
              f'{len(parts)} arrangement(s) up to symmetry')
    return defect, len(found), len(reps), len(sets)


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
    t0 = time.time()
    shapes = W.enumerate_convex(6 * nmax * nmax - 1)
    print(f'pieces enumerated by lattice walks in {time.time() - t0:.1f}s', flush=True)
    for n in range(1, nmax + 1):
        run(n, shapes)
    print(f'TOTAL TIME {time.time() - t0:.1f}s')
