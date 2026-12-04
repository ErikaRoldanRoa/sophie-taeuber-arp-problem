#!/usr/bin/env python3
"""Minimum defect of hex(N) on the geometry and the search of independent/side5_indep.py,
for a side N that program was not run on.

    python3 min_defect_walks.py N

side5_indep.py enumerates every convex polyiamond of area < 6 N^2 with sides up to half that
area, which costs (3 N^2)^4 steps. A piece inside hex(N) has every side <= 2N (a side lies on
a lattice line, and the longest lattice segment in hex(N) has length 2N), so the same walk is
run here with sides <= 2N; everything else is side5_indep.py unchanged: area_int, rasterize,
is_convex, canon, then its solve() (area windows, Algorithm X, at most one piece per class).
"""
import os
import sys
import time

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'independent'))
import side5_indep as W                                   # noqa: E402

if not __debug__:
    raise SystemExit('run without -O: the checks of this program are assert statements')


def enumerate_convex_bounded(n, only_divisors=False):
    """Classes of convex polyiamonds with all sides <= 2n, by area. With only_divisors, only
    the areas that divide 6 n^2 (the pieces of a perfect partition of hex(n))."""
    max_area = 6 * n * n - 1
    shapes = {}
    rng = range(2 * n + 1)
    for s0 in rng:
        for s1 in rng:
            for s2 in rng:
                for s3 in rng:
                    s4 = s0 + s1 - s3
                    s5 = s2 + s3 - s0
                    if s4 < 0 or s5 < 0 or s4 > 2 * n or s5 > 2 * n:
                        continue
                    s = (s0, s1, s2, s3, s4, s5)
                    if sum(1 for x in s if x) < 3:
                        continue
                    a = W.area_int(s)
                    if not (1 <= a <= max_area):
                        continue
                    if only_divisors and (6 * n * n) % a:
                        continue
                    cells = W.rasterize(s)
                    assert len(cells) == a, (s, a, len(cells))
                    assert W.is_convex(cells), s
                    shapes.setdefault(a, set()).add(W.canon(cells))
    return shapes


if __name__ == '__main__':
    n = int(sys.argv[1])
    t0 = time.time()
    shapes = enumerate_convex_bounded(n)
    print(f'convex polyiamonds with all sides <= {2 * n} and area < {6 * n * n}: '
          f'{sum(len(v) for v in shapes.values())} classes ({time.time() - t0:.1f}s)', flush=True)
    k, areas = W.solve(n, shapes)
    print(f'\nhex({n}): minimum defect = {k}; witness areas {areas}')
    print(f'TOTAL TIME {time.time() - t0:.1f}s')
