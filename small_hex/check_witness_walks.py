#!/usr/bin/env python3
"""Verify a witness (witnesses/*.json, cells in cube coordinates) with the geometry of
independent/side5_indep.py: exact cover of the hexagon, every piece convex by its boundary-loop
test, pieces pairwise non-congruent by its canonical form. small_hex_boxes.py --check-cube does
the same with the box geometry; a witness is accepted when both agree.

    python3 check_witness_walks.py witnesses/FILE.json [...]
"""
import json
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'independent'))
import side5_indep as W                                   # noqa: E402

if not __debug__:
    raise SystemExit('run without -O: the checks of this program are assert statements')


def to_walk(m):
    # up-triangle m (sum -1) is T0(i, j) with m = (i-j, j, -i-1); down-triangle (sum -2) is
    # T1(i, j) with m = (i-j-1, j, -i-1)
    i, j = -m[2] - 1, m[1]
    if sum(m) == -1:
        assert m[0] == i - j
        return (i, j, 0)
    assert sum(m) == -2 and m[0] == i - j - 1
    return (i, j, 1)


def check(label, n, raw, quiet=False):
    pieces = [frozenset(to_walk(tuple(m)) for m in p) for p in raw]
    assert all(len(p) == len(q) for p, q in zip(pieces, raw))
    union = set().union(*pieces)
    assert sum(len(p) for p in pieces) == len(union) == 6 * n * n, 'overlap or wrong size'
    board = W.hex_cells(n)
    di = min(c[0] for c in board) - min(c[0] for c in union)
    dj = min(c[1] for c in board) - min(c[1] for c in union)
    assert {(i + di, j + dj, t) for i, j, t in union} == set(board), 'not the hexagon'
    assert all(W.is_convex(p) for p in pieces), 'a piece is not convex'
    keys = [W.canon(p) for p in pieces]
    assert len(set(keys)) == len(keys) >= 2, 'two congruent pieces'
    areas = sorted(len(p) for p in pieces)
    if not quiet:
        print(f'{label}: hex({n}), {len(pieces)} pieces, areas {areas}, defect '
              f'{areas[-1] - areas[0]}: exact cover, every piece convex, pairwise non-congruent '
              f'(walk geometry)')
    return areas, frozenset(pieces)


for path in sys.argv[1:]:
    data = json.load(open(path))
    if 'partitions' in data:                   # hexN_all_optimal.json: every partition in turn
        seen = set()
        for k, part in enumerate(data['partitions']):
            areas, key = check(f'{path} [{k}]', data['n'], part, quiet=True)
            assert areas[-1] - areas[0] == data['defect']
            seen.add(key)
        assert len(seen) == len(data['partitions'])
        print(f'{path}: hex({data["n"]}), {len(seen)} partition(s) of defect '
              f'{data["defect"]}, pairwise different, each an exact cover by convex, pairwise non-congruent pieces '
              f'(walk geometry)')
    else:
        check(path, data['n'], data['pieces'])
