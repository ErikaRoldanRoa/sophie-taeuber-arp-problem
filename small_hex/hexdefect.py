#!/usr/bin/env python3
"""Minimum defect of hex(N) for larger N: the same two methods as for N <= 6, with the
exhaustive searches done by the compiled engines in engine/.

    python3 hexdefect.py boxes N [--from B] [--to B] [--jobs J] [--only-window M] [--parts P]
    python3 hexdefect.py walks N [--from B] [--to B] [--jobs J] [--only-window M] [--parts P]
    python3 hexdefect.py boxes N --to 0 --divisor-areas [--engine lowcell_big] [--timeout S]
    python3 hexdefect.py walks N --to 0 --divisor-areas [--timeout S]
                                    (perfect partitions only; lowcell_big for boxes, N >= 14)
    python3 hexdefect.py boxes N --min-area M ...     (only partitions with pieces of area >= M)
    python3 hexdefect.py boxes N --from B --to B --engine dlx --timeout S --desc   (look for a cover,
                                                 largest pieces first)
    python3 hexdefect.py nowindow N B0 B1      (boxes, no window and no area-sum test)
    python3 hexdefect.py split boxes N LO HI PARTS [--jobs J]   (one window, PARTS processes)
    python3 hexdefect.py countall N B [--jobs J] [--geom walks] [--out DIR]   (every partition
                                     of defect exactly B; boxes + lowcell, or walks + highcell)
    python3 hexdefect.py selftest
    python3 hexdefect.py enginetest [heavy]    (the three compiled searches against one another)
    python3 hexdefect.py walks N --engine highcell ...          (the walk pieces with the third search)

boxes : pieces = coordinate boxes (tight_boxes below, integers only, validated against
        small_hex_boxes.Board by selftest); search = engine/lowcell (bit masks, lowest
        uncovered cell).
walks : pieces = closed lattice walks, rasterised (independent/side5_indep.py: its area,
        rasteriser, convexity test, canonical form, placements, area-sum test);
        search = engine/dlx (dancing links, fewest-rows column).
The two share no geometry code and no search code.
A third search, engine/highcell (bit masks, highest uncovered cell, iterative), shares no code
with the two others; --engine highcell runs it on either geometry.

For B = --from .. --to and every window [m, m+B] that passes the area-sum test, the engine
decides whether hex(N) is an exact cover by pieces of the window, at most one per class. A
window is IMPOSSIBLE only when the engine reports complete=1 with no solution. The first B
with a cover is the minimum defect, provided every smaller B was run and found impossible.
Witnesses are written to witnesses/ as lists of cells in cube coordinates.
With --timeout a window stopped by the limit is reported UNDECIDED and its bound is then
UNDECIDED too, never IMPOSSIBLE: a run with a time limit can only find covers (upper bounds).
With --parts P every window is searched by P processes of the engine (its PART NPARTS mode);
the window has no cover when all P end with complete=1 and no solution.
With --min-area M only the windows [m, m+B] with m >= M are searched: the minimum defect among
the partitions whose smallest piece has area at least M. For M = N^2 + 1 these are the
partitions into at most five pieces, as long as the defect found is smaller than N^2 / 4
(five pieces of defect B have smallest area at least (6 N^2 - 4 B) / 5 > N^2, and six pieces
of area more than N^2 do not fit).
With --max-area M (only with --timeout) the windows with m > M are left out: a search for a
cover among the smaller pieces, which excludes nothing.
"""
import json
import multiprocessing as mp
import os
import subprocess
import sys
import atexit
import platform
import shutil
import tempfile
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'independent'))

if not __debug__:
    raise SystemExit('run without -O: the checks of this program are assert statements')


def tight_boxes(n):
    """Every tight box inside hex(n) with positive widths, once each, with its area.

    For given (l1, h1, l2, h2) the six tightness conditions (each bound attained by a point
    of the box on the plane z1 + z2 + z3 = 0) read
        max(-n, -h1-h2) <= l3 <= min(-h1-l2, -h2-l1),
        max(-l1-h2, -l2-h1) <= h3 <= min(n, -l1-l2).
    Area: the triangle {z_i >= l_i} has side T = -(l1+l2+l3) and T^2 cells; the bound
    z_i <= h_i cuts off the corner triangle of side T - w_i (w_i = h_i - l_i) when that is
    positive, and in a tight box the three corners do not overlap. So
        area = T^2 - sum_i max(0, T - w_i)^2.
    Both statements are checked against small_hex_boxes.Board (cells counted one by one,
    all (2n+1)^6 candidate boxes) for every n <= 7 by `python3 hexdefect.py selftest`."""
    for l1 in range(-n, n):
        for h1 in range(l1 + 1, n + 1):
            for l2 in range(-n, n):
                for h2 in range(l2 + 1, n + 1):
                    a3, b3 = max(-n, -h1 - h2), min(-h1 - l2, -h2 - l1)
                    a4, b4 = max(-l1 - h2, -l2 - h1), min(n, -l1 - l2)
                    for l3 in range(a3, b3 + 1):
                        T = -(l1 + l2 + l3)
                        for h3 in range(max(a4, l3 + 1), b4 + 1):
                            area = T * T
                            for w in (h1 - l1, h2 - l2, h3 - l3):
                                if T > w:
                                    area -= (T - w) * (T - w)
                            if area > 0:
                                yield (l1, l2, l3), (h1, h2, h3), area


class BoxGeometry:
    name, engine = 'boxes', 'lowcell'

    def __init__(self, n, divisor_areas=False):
        import small_hex_boxes as S
        self.S = S
        self.n = n
        self.cells = S.hex_cells(n)
        self.total = len(self.cells)
        self.index = {m: i for i, m in enumerate(self.cells)}
        self.by_area = {}
        self.class_of = {}
        npieces = 0
        for l, h, area in tight_boxes(n):
            if area == self.total:
                continue
            if divisor_areas and self.total % area:
                continue             # a perfect partition uses one area, a divisor of 6 n^2
            k = S.class_key(l, h)
            cid = self.class_of.setdefault(k, len(self.class_of))
            self.by_area.setdefault(area, []).append((l, h, cid))
            npieces += 1
        self.count_by_area = {a: len({c for _, _, c in v}) for a, v in self.by_area.items()}
        self.info = (f'{npieces} convex polyiamonds placed inside, '
                     f'{len(self.class_of)} congruence classes')
        if divisor_areas:
            self.info += ' (only the pieces whose area divides the area of the hexagon)'

    def possible(self, lo, hi):
        reach = {0}
        for a in range(lo, hi + 1):
            c = self.count_by_area.get(a, 0)
            reach = {r + x * a for r in reach for x in range(c + 1) if r + x * a <= self.total}
        return self.total in reach

    def rows(self, lo, hi):
        out = []
        for a in range(lo, hi + 1):
            for l, h, cid in self.by_area.get(a, []):
                cells = sorted(self.index[m] for m in self.S.box_cells(l, h))
                assert len(cells) == a
                out.append((cid, cells, None))
        # the engine tries the rows of a cell in file order: keep small_hex_boxes' order
        return out, len(self.class_of)

    def cube_cells(self, row):
        return [list(self.cells[i]) for i in row[1]]


WALK_PROCS = 6
_walk = {}


def _walk_init(n):
    import side5_indep as W
    board = W.hex_cells(n)
    _walk['W'], _walk['board'] = W, board
    _walk['bbox'] = (min(c[0] for c in board), max(c[0] for c in board),
                     min(c[1] for c in board), max(c[1] for c in board))


def _walk_count(sk):
    return len(_walk['W'].placements_of(sk, _walk['board'], _walk['bbox']))


class WalkGeometry:
    name, engine = 'walks', 'dlx'

    def __init__(self, n, divisor_areas=False):
        import side5_indep as W
        import min_defect_walks as M
        self.W = W
        shapes = M.enumerate_convex_bounded(n, only_divisors=divisor_areas)
        self.fullboard = W.hex_cells(n)
        self.total = len(self.fullboard)
        assert self.total == 6 * n * n
        self.board = sorted(self.fullboard)
        self.index = {c: i for i, c in enumerate(self.board)}
        self.bbox = (min(c[0] for c in self.board), max(c[0] for c in self.board),
                     min(c[1] for c in self.board), max(c[1] for c in self.board))
        self.fit, self.cid, self.cache = {}, {}, {}
        nplaced = 0
        todo = [(area, sk) for area in sorted(shapes) if area < self.total
                for sk in sorted(shapes[area])]
        # the number of placements of each class (side5_indep.placements_of), in parallel
        with mp.Pool(WALK_PROCS, initializer=_walk_init, initargs=(n,)) as pool:
            counts = pool.map(_walk_count, [sk for _, sk in todo], chunksize=8)
        for (area, sk), k in zip(todo, counts):
            if k:
                self.fit.setdefault(area, []).append(sk)
                self.cid[sk] = len(self.cid)
                nplaced += k
        self.fit_count = {a: len(v) for a, v in self.fit.items()}
        self.info = (f'{nplaced} convex polyiamonds placed inside, '
                     f'{len(self.cid)} congruence classes')
        if divisor_areas:
            self.info += ' (only the pieces whose area divides the area of the hexagon)'

    def possible(self, lo, hi):
        win = list(range(lo, hi + 1))
        return self.W.area_sum_possible(self.total, win, [self.fit_count.get(a, 0) for a in win])

    def rows(self, lo, hi):
        out = []
        for a in range(lo, hi + 1):
            for sk in self.fit.get(a, []):
                if sk not in self.cache:
                    ps = self.W.placements_of(sk, self.fullboard, self.bbox)
                    self.cache[sk] = sorted(sorted(self.index[c] for c in cov) for cov in ps)
                for cells in self.cache[sk]:
                    out.append((self.cid[sk], cells, None))
        return out, len(self.cid)

    def cube_cells(self, row):
        # cell (i, j, t) of side5_indep.py: cartesian (i - j/2, j sqrt3/2), i.e. the point
        # (i - j) u + j v in the basis u = (1,0), v = (1/2, sqrt3/2) of the paper; T0 has
        # vertices (i,j),(i+1,j),(i+1,j+1): the up-triangle m = (i-j, j, -i-1); T1 has
        # (i,j),(i,j+1),(i+1,j+1): the down-triangle m = (i-j-1, j, -i-1).
        out = []
        for k in row[1]:
            i, j, t = self.board[k]
            out.append([i - j, j, -i - 1] if t == 0 else [i - j - 1, j, -i - 1])
        return out


def selftest():
    """tight_boxes against small_hex_boxes.Board, n = 1..7: same boxes, same areas, same
    classes; and the two geometries give the same numbers of placed pieces per area."""
    import small_hex_boxes as S
    for n in range(1, 8):
        B = S.Board(n, verbose=False)
        ref = sorted((l, h, area) for mask, area, cid, l, h in B.pieces)
        got = sorted((l, h, a) for l, h, a in tight_boxes(n) if a != B.total)
        assert ref == got, n
        G = BoxGeometry(n)
        assert len(G.class_of) == B.nclasses and G.count_by_area == B.count_by_area
        print(f'hex({n}): {len(got)} tight boxes, areas and {B.nclasses} classes agree with '
              f'the cell-by-cell enumeration', flush=True)
    for n in range(1, 6):
        G, Wg = BoxGeometry(n), WalkGeometry(n)
        per_area_b = {a: len(v) for a, v in G.by_area.items()}
        per_area_w = {a: len(Wg.rows(a, a)[0]) for a in Wg.fit}
        assert per_area_b == per_area_w and G.count_by_area == Wg.fit_count, n
        print(f'hex({n}): boxes and walks give the same number of placed pieces and of '
              f'classes for every area', flush=True)


def enginetest(heavy):
    """The three compiled searches against one another, on windows small enough to count every
    cover. For each window: the same number of covers in count mode; for each engine the PART
    NPARTS mode adds up to that number for 2, 5 and 13 parts, every part complete; in mode
    first a printed solution is an exact cover with at most one piece per class, and there is
    none exactly when the count is 0. With `heavy`, two larger windows are counted by
    lowcell and highcell only (dlx would take hours on them in count mode), split in 5 parts.

    On the box geometry lowcell and highcell must print the SAME number of nodes in count mode:
    the point reflection of the hexagon reverses the order of the cells and maps the pieces of
    a window onto themselves, so the two search trees are mirror images. The test asserts it."""
    tmp = scratch('hexdefect_enginetest_')

    def run(engine, path, mode, *extra):
        out = subprocess.run([os.path.join(HERE, 'engine', engine), path, mode, *extra],
                             capture_output=True, text=True, check=True).stdout.strip().splitlines()
        assert out[-1].startswith('RESULT'), out[-1]
        res = dict(kv.split('=') for kv in out[-1].split()[1:])
        return int(res['solutions']), int(res['nodes']), res['complete'], \
            [l for l in out if l.startswith('SOL')]

    light = [(1, 1, 3), (2, 2, 6), (2, 3, 6), (3, 6, 9), (3, 5, 8), (3, 11, 16), (4, 8, 12),
             (4, 9, 12), (4, 29, 34), (5, 36, 39), (5, 35, 38), (6, 20, 23), (6, 13, 16)]
    big = [(6, 12, 16), (7, 31, 35)] if heavy else []
    geoms = {}
    for n, lo, hi in light + big:
        geom = geoms.setdefault(n, BoxGeometry(n))
        engines = ('lowcell', 'dlx', 'highcell') if (n, lo, hi) in light else ('lowcell', 'highcell')
        rows, ncl = geom.rows(lo, hi)
        path = os.path.join(tmp, f'boxes_{n}_{lo}_{hi}.txt')
        with open(path, 'w') as f:
            f.write(f'{geom.total} {ncl} {len(rows)}\n')
            for cid, cells, _ in rows:
                f.write(f'{cid} {len(cells)} ' + ' '.join(map(str, cells)) + '\n')
        count, nodes = {}, {}
        for e in engines:
            count[e], nodes[e], complete, _ = run(e, path, 'count', '0')
            assert complete == '1', (e, n, lo, hi)
            for nparts in ((2, 5, 13) if (n, lo, hi) in light else (5,)):
                parts = [run(e, path, 'count', '0', str(i), str(nparts)) for i in range(nparts)]
                assert sum(p[0] for p in parts) == count[e], (e, n, lo, hi, nparts)
                assert all(p[2] == '1' for p in parts), (e, n, lo, hi, nparts)
            sols, _, complete, printed = run(e, path, 'first')
            if count[e]:
                assert sols == 1 and complete == '0' and len(printed) == 1, (e, n, lo, hi)
                sol = [rows[int(x)] for x in printed[0].split()[1:]]
                assert sorted(c for row in sol for c in row[1]) == list(range(geom.total))
                assert len({row[0] for row in sol}) == len(sol) >= 2
            else:
                assert sols == 0 and complete == '1' and not printed, (e, n, lo, hi)
        assert len(set(count.values())) == 1, (n, lo, hi, count)
        assert nodes['lowcell'] == nodes['highcell'], (n, lo, hi, nodes)
        print(f'hex({n}) window {lo}..{hi}: {count["lowcell"]} covers in '
              f'{", ".join(engines)}; nodes ' + ', '.join(f'{e} {nodes[e]}' for e in engines)
              + '; the split runs add up', flush=True)
        os.remove(path)
    os.rmdir(tmp)
    print('enginetest: PASS', flush=True)


def nowindow(n, b0, b1):
    """Window-free check on the box geometry: for B = b0..b1, one search over all partitions
    whose areas stay within a spread of B (engine/nowindow), no window, no area-sum test."""
    t0 = time.time()
    geom = BoxGeometry(n)
    rows, ncl = geom.rows(1, geom.total - 1)
    tmp = scratch()
    path = os.path.join(tmp, f'all_{n}.txt')
    with open(path, 'w') as f:
        f.write(f'{geom.total} {ncl} {len(rows)}\n')
        for cid, cells, _ in rows:
            f.write(f'{cid} {len(cells)} ' + ' '.join(map(str, cells)) + '\n')
    print(f'hex({n}) [boxes + nowindow]: {geom.total} cells; {geom.info}; every piece in one '
          f'instance ({time.time() - t0:.1f}s)', flush=True)
    for bound in range(b0, b1 + 1):
        tb = time.time()
        out = subprocess.run([os.path.join(HERE, 'engine', 'nowindow'), path, str(bound)],
                             capture_output=True, text=True)
        lines = out.stdout.strip().splitlines()
        assert out.returncode == 0 and lines[-1].startswith('RESULT'), (out.returncode, lines[-2:])
        res = dict(kv.split('=') for kv in lines[-1].split()[1:])
        if res['solutions'] == '0':
            assert res['complete'] == '1'
            print(f'  spread <= {bound}: IMPOSSIBLE, no window, no area-sum test '
                  f'({res["nodes"]} nodes, {time.time() - tb:.1f}s)', flush=True)
            continue
        sol = [rows[int(r)] for r in lines[0].split()[1:]]
        areas = sorted(len(r[1]) for r in sol)
        assert sum(areas) == geom.total and len({r[0] for r in sol}) == len(sol) >= 2
        assert areas[-1] - areas[0] <= bound
        print(f'  spread <= {bound}: ACHIEVED, {len(sol)} pieces, areas {areas} '
              f'({res["nodes"]} nodes, {time.time() - tb:.1f}s)', flush=True)
        break
    os.remove(path)
    print(f'TOTAL TIME {time.time() - t0:.1f}s', flush=True)


def split(geom_name, n, lo, hi, parts, jobs):
    """One window searched exhaustively by `parts` processes of the geometry's engine (see the
    PART NPARTS mode of lowcell.c and dlx.c): the choices of the second piece are dealt out
    between the processes."""
    t0 = time.time()
    geom = BoxGeometry(n) if geom_name == 'boxes' else WalkGeometry(n)
    assert geom.possible(lo, hi), 'this window is excluded by the area sum'
    rows, ncl = geom.rows(lo, hi)
    tmp = scratch()
    path = os.path.join(tmp, f'{geom.name}_{n}_{lo}_{hi}.txt')
    with open(path, 'w') as f:
        f.write(f'{geom.total} {ncl} {len(rows)}\n')
        for cid, cells, _ in rows:
            f.write(f'{cid} {len(cells)} ' + ' '.join(map(str, cells)) + '\n')
    print(f'hex({n}) [{geom.name} + {geom.engine}, {parts} parts]: window {lo}..{hi}, {len(rows)} placed '
          f'pieces ({time.time() - t0:.1f}s)', flush=True)
    pending, running, nodes, hit, done = list(range(parts)), {}, 0, None, 0
    while pending or running:
        while pending and len(running) < jobs:
            i = pending.pop(0)
            running[i] = (subprocess.Popen([os.path.join(HERE, 'engine', geom.engine), path, 'first',
                                            '0', str(i), str(parts)],
                                           stdout=subprocess.PIPE, text=True), time.time())
        time.sleep(0.2)
        for i in list(running):
            proc, ts = running[i]
            if proc.poll() is None:
                continue
            out = proc.stdout.read().strip().splitlines()
            del running[i]
            assert proc.returncode == 0 and out[-1].startswith('RESULT'), (i, out[-2:])
            res = dict(kv.split('=') for kv in out[-1].split()[1:])
            nodes += int(res['nodes'])
            done += 1
            sols = [l for l in out if l.startswith('SOL')]
            print(f'    part {i} of {parts}: {"COVER FOUND" if sols else "no cover"}, '
                  f'{res["nodes"]} nodes, complete={res["complete"]} ({time.time() - ts:.1f}s)',
                  flush=True)
            if sols and hit is None:
                hit = [rows[int(r)] for r in sols[0].split()[1:]]
            elif not sols:
                assert res['complete'] == '1'
        if hit:
            for i in list(running):
                running[i][0].kill()
            running, pending = {}, []
    os.remove(path)
    if hit is None:
        print(f'  window {lo}..{hi}: NO COVER ({done} of {parts} parts, all complete, {nodes} nodes, '
              f'{time.time() - t0:.1f}s)', flush=True)
        return
    pieces = [geom.cube_cells(r) for r in hit]
    areas = sorted(len(p) for p in pieces)
    assert sum(areas) == geom.total and len({r[0] for r in hit}) == len(hit) >= 2
    wpath = os.path.join(HERE, 'witnesses',
                         f'hex{n}_defect{areas[-1] - areas[0]}_{geom.name}-split.json')
    json.dump({'n': n, 'defect': areas[-1] - areas[0], 'areas': areas,
               'found_by': f'{geom.name} + {geom.engine} ({parts} parts)', 'pieces': pieces}, open(wpath, 'w'))
    print(f'  window {lo}..{hi}: COVER FOUND; {len(pieces)} pieces, areas {areas} '
          f'({time.time() - t0:.1f}s)\n  witness: {os.path.relpath(wpath, HERE)}', flush=True)


def countall(n, bound, jobs, geom_name='boxes', engine=None, out_dir=None):
    """Every partition of hex(n) of defect exactly `bound` (an engine in count mode, all
    windows), then orbits under the 12 symmetries of the hexagon and sets of pieces. Meant for
    bound = S(n). Default: boxes + lowcell, the symmetries as signed permutations of the cube
    coordinates. With --geom walks: the walk pieces, engine/highcell, and the symmetries of
    all_optimal_walks.py (rotations and reflections of side5_indep.py about the centre): no
    code in common with the default. With --out DIR, one partition of each orbit is written
    to DIR/hexN_all_optimal.json (cells in cube coordinates; boxes only)."""
    t0 = time.time()
    geom = BoxGeometry(n) if geom_name == 'boxes' else WalkGeometry(n)
    engine = engine or ('lowcell' if geom_name == 'boxes' else 'highcell')
    tmp = scratch()
    windows = [m for m in range(1, geom.total) if geom.possible(m, m + bound)]
    found = set()
    pending, running = list(windows), {}
    while pending or running:
        while pending and len(running) < jobs:
            m = pending.pop(0)
            rows, ncl = geom.rows(m, m + bound)
            path = os.path.join(tmp, f'c_{n}_{m}.txt')
            with open(path, 'w') as f:
                f.write(f'{geom.total} {ncl} {len(rows)}\n')
                for cid, cells, _ in rows:
                    f.write(f'{cid} {len(cells)} ' + ' '.join(map(str, cells)) + '\n')
            out = open(path + '.out', 'w')
            running[m] = (subprocess.Popen([os.path.join(HERE, 'engine', engine), path, 'count',
                                            '1000000000'], stdout=out), rows, path, out)
        time.sleep(0.1)
        for m in list(running):
            proc, rows, path, out = running[m]
            if proc.poll() is None:
                continue
            out.close()
            del running[m]
            assert proc.returncode == 0
            last = None
            for line in open(path + '.out'):
                if line.startswith('SOL'):
                    part = [rows[int(r)] for r in line.split()[1:]]
                    sizes = [len(r[1]) for r in part]
                    if min(sizes) == m and max(sizes) - m == bound:
                        found.add(frozenset((r[0], tuple(r[1])) for r in part))
                last = line
            assert last.startswith('RESULT') and 'complete=1' in last, (m, last)
            os.remove(path)
            os.remove(path + '.out')
    # symmetries of the hexagon as permutations of cell indices
    maps = []
    if geom_name == 'boxes':
        import small_hex_boxes as S
        for p in S.PERMS:
            for neg in (False, True):
                def f(mm, p=p, neg=neg):
                    q = (mm[p[0]], mm[p[1]], mm[p[2]])
                    return (-q[0] - 1, -q[1] - 1, -q[2] - 1) if neg else q
                maps.append([geom.index[f(mm)] for mm in geom.cells])
    else:
        import all_optimal_walks as A
        for g in A.hexagon_symmetries(n):
            maps.append([geom.index[g(c)] for c in geom.board])
    assert len(maps) == 12 and all(sorted(g) == list(range(geom.total)) for g in maps)
    assert len({tuple(g) for g in maps}) == 12
    plain = {frozenset(frozenset(cells) for _, cells in part): part for part in found}
    seen, reps = set(), []
    for key in sorted(plain, key=lambda k: sorted(sorted(c) for c in k)):
        if key in seen:
            continue
        orbit = {frozenset(frozenset(g[c] for c in piece) for piece in key) for g in maps}
        assert orbit <= set(plain)
        seen |= orbit
        reps.append(key)
    sets = {}
    for key in reps:
        sets.setdefault(frozenset(cid for cid, _ in plain[key]), []).append(key)
    by_r = {}
    for key in reps:
        by_r[len(key)] = by_r.get(len(key), 0) + 1
    print(f'hex({n}) [{geom_name} + {engine}], defect exactly {bound}: {len(plain)} partitions as '
          f'placed, {len(reps)} up to the symmetries of the hexagon, {len(sets)} different sets of '
          f'pieces; by number of pieces {dict(sorted(by_r.items()))} ({len(windows)} windows, '
          f'{time.time() - t0:.1f}s)', flush=True)
    order = sorted(sets.items(), key=lambda kv: (len(kv[0]), sorted(len(c) for c in kv[1][0])))
    for cids, keys in order:
        print(f'    {len(cids)} pieces, areas {sorted(len(c) for c in keys[0])}, {len(keys)} '
              f'arrangement(s) up to symmetry', flush=True)
    if out_dir and geom_name == 'boxes':
        parts = [[[list(geom.cells[c]) for c in sorted(piece)]
                  for piece in sorted(key, key=lambda q: (len(q), sorted(q)))]
                 for _, keys in order for key in keys]
        path = os.path.join(out_dir, f'hex{n}_all_optimal.json')
        json.dump({'n': n, 'defect': bound, 'partitions': parts}, open(path, 'w'))
        print(f'    one partition of each orbit: {os.path.relpath(path, HERE)}', flush=True)


def header():
    """The first lines of every log: what was run, on which code, with which compiler."""
    def sh(cmd):
        try:
            return subprocess.run(cmd, capture_output=True, text=True, cwd=HERE).stdout.strip()
        except OSError:
            return ''
    commit = sh(['git', 'rev-parse', '--short', 'HEAD']) or 'unknown'
    dirty = sh(['git', 'status', '--porcelain', '--', 'hexdefect.py', 'small_hex_boxes.py',
                'engine', 'independent'])
    cc = (sh(['cc', '--version']).splitlines() or ['unknown'])[0]
    print(f'# command: python3 hexdefect.py {" ".join(sys.argv[1:])}')
    print(f'# code: commit {commit}' + (', with uncommitted changes to the programs' if dirty else ''))
    print(f'# engines: compiled with cc -O2 ({cc})')
    print(f'# machine: {platform.platform()}, Python {platform.python_version()}')
    print(f'# started: {time.strftime("%Y-%m-%d %H:%M")} local time', flush=True)


def scratch(prefix='hexdefect_'):
    """A temporary directory for the instance files, removed when the program ends."""
    tmp = tempfile.mkdtemp(prefix=prefix)
    atexit.register(shutil.rmtree, tmp, True)
    return tmp


def main():
    args = sys.argv[1:]
    header()
    if args[0] == 'selftest':
        return selftest()
    if args[0] == 'enginetest':
        return enginetest('heavy' in args)
    if args[0] == 'countall':
        jobs = int(args[args.index('--jobs') + 1]) if '--jobs' in args else 6
        return countall(int(args[1]), int(args[2]), jobs,
                        args[args.index('--geom') + 1] if '--geom' in args else 'boxes',
                        args[args.index('--engine') + 1] if '--engine' in args else None,
                        args[args.index('--out') + 1] if '--out' in args else None)
    if args[0] == 'split':
        jobs = int(args[args.index('--jobs') + 1]) if '--jobs' in args else 8
        return split(args[1], int(args[2]), int(args[3]), int(args[4]), int(args[5]), jobs)
    if args[0] == 'nowindow':
        return nowindow(int(args[1]), int(args[2]), int(args[3]))
    geom_name, n = args[0], int(args[1])

    def opt(name, default):
        return int(args[args.index(name) + 1]) if name in args else default
    b0, b1, jobs = opt('--from', 0), opt('--to', 12), opt('--jobs', 8)
    only = opt('--only-window', None)
    timeout = opt('--timeout', None)
    parts = opt('--parts', 1)
    min_area = opt('--min-area', 1)
    max_area = opt('--max-area', None)     # with --timeout: where a search for covers starts
    t0 = time.time()
    divisor_areas = '--divisor-areas' in args
    if divisor_areas:                      # the perfect partitions only, on large hexagons
        assert b0 == b1 == 0, '--divisor-areas: only with --to 0'
    geom = (BoxGeometry(n, divisor_areas) if geom_name == 'boxes'
            else WalkGeometry(n, divisor_areas))
    if '--engine' in args:                 # e.g. boxes with dlx, to look for a cover quickly
        geom.engine = args[args.index('--engine') + 1]
    print(f'hex({n}) [{geom.name} + {geom.engine}]: {geom.total} cells; {geom.info} '
          f'({time.time() - t0:.1f}s)', flush=True)
    if min_area > 1:
        print(f'  only the partitions whose smallest piece has area at least {min_area}',
              flush=True)
    tmp = scratch()
    os.makedirs(os.path.join(HERE, 'witnesses'), exist_ok=True)
    for bound in range(b0, b1 + 1):
        tb = time.time()
        windows = [m for m in range(min_area, geom.total if max_area is None else max_area + 1)
                   if (only is None or m == only) and geom.possible(m, m + bound)]
        skipped = (geom.total - min_area if only is None else 1) - len(windows)
        if max_area is not None:
            assert timeout is not None, '--max-area leaves windows out: only with --timeout'
        pending = list(windows)[::-1] if '--desc' in args else list(windows)
        state, queue, running = {}, [], {}      # one window = `parts` engine processes
        nodes = 0
        hit = None
        done = 0
        undecided = []

        def close_window(m):
            nonlocal nodes, done
            st = state.pop(m)
            os.remove(st['path'])
            label = '' if parts == 1 else f' [{parts} parts]'
            if st['timed_out']:
                undecided.append(m)
                print(f'    window {m}..{m + bound}: {len(st["rows"])} placed pieces, '
                      f'UNDECIDED (stopped after {timeout}s){label}', flush=True)
                return
            nodes += st['nodes']
            done += 1
            print(f'    window {m}..{m + bound}: {len(st["rows"])} placed pieces, '
                  f'{"COVER FOUND" if st["sol"] else "no cover"}, {st["nodes"]} nodes, '
                  f'complete={0 if st["sol"] else 1} ({time.time() - st["t0"]:.1f}s){label}',
                  flush=True)

        while pending or queue or running:
            while len(running) < jobs and (queue or pending):
                if not queue:
                    m = pending.pop(0)
                    rows, ncl = geom.rows(m, m + bound)
                    path = os.path.join(tmp, f'{geom.name}_{n}_{m}_{m + bound}.txt')
                    with open(path, 'w') as f:
                        f.write(f'{geom.total} {ncl} {len(rows)}\n')
                        for cid, cells, _ in rows:
                            f.write(f'{cid} {len(cells)} ' + ' '.join(map(str, cells)) + '\n')
                    state[m] = {'rows': rows, 'path': path, 'left': parts, 'nodes': 0,
                                't0': time.time(), 'timed_out': False, 'sol': None}
                    queue.extend((m, i) for i in range(parts))
                m, i = queue.pop(0)
                cmd = [os.path.join(HERE, 'engine', geom.engine), state[m]['path'], 'first']
                if parts > 1:
                    cmd += ['0', str(i), str(parts)]
                running[(m, i)] = (subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True),
                                   time.time())
            time.sleep(0.05)
            for key in list(running):
                proc, ts = running[key]
                m = key[0]
                st = state[m]
                if proc.poll() is None:
                    if timeout is not None and time.time() - ts > timeout:
                        proc.kill()
                        del running[key]
                        st['timed_out'] = True
                        st['left'] -= 1
                        if st['left'] == 0:
                            close_window(m)
                    continue
                out = proc.stdout.read().strip().splitlines()
                del running[key]
                assert out and out[-1].startswith('RESULT') and proc.returncode == 0, (key, out[-3:])
                res = dict(kv.split('=') for kv in out[-1].split()[1:])
                st['nodes'] += int(res['nodes'])
                st['left'] -= 1
                sols = [l for l in out if l.startswith('SOL')]
                if sols:
                    st['sol'] = [st['rows'][int(r)] for r in sols[0].split()[1:]]
                    if hit is None:
                        hit = (m, st['sol'])
                else:
                    assert res['complete'] == '1'
                if st['left'] == 0:
                    close_window(m)
            if hit:
                for key in list(running):
                    running[key][0].kill()
                for m in list(state):
                    st = state[m]
                    if st['sol']:
                        st['left'] = 0
                        close_window(m)
                    else:
                        os.remove(state.pop(m)['path'])
                running, queue, pending = {}, [], []
        if hit is None and undecided:
            print(f'  defect <= {bound}: UNDECIDED ({len(undecided)} windows stopped by the time '
                  f'limit: {undecided}; {done} searched exhaustively, {time.time() - tb:.1f}s)',
                  flush=True)
            continue
        if hit is None and max_area is not None:
            print(f'  defect <= {bound}: NO COVER in the {done} windows searched; the windows with '
                  f'smallest area above {max_area} were left out, so nothing is excluded '
                  f'({time.time() - tb:.1f}s)', flush=True)
            continue
        if hit is None and only is not None:
            print(f'  only window {only}..{only + bound} was looked at: this run says nothing of '
                  f'defect <= {bound} ({time.time() - tb:.1f}s)', flush=True)
            continue
        if hit is None:
            assert done == len(windows), (done, len(windows))
            print(f'  defect <= {bound}: IMPOSSIBLE ({skipped} windows excluded by the area sum, '
                  f'{done} searched exhaustively, {nodes} nodes, {time.time() - tb:.1f}s)',
                  flush=True)
            continue
        m, sol = hit
        pieces = [geom.cube_cells(r) for r in sol]
        areas = sorted(len(p) for p in pieces)
        assert sum(areas) == geom.total and len(pieces) >= 2
        assert len({r[0] for r in sol}) == len(sol)
        tag = geom.name if geom.engine in ('lowcell', 'dlx') and (
            (geom.name, geom.engine) in (('boxes', 'lowcell'), ('walks', 'dlx'))) else \
            f'{geom.name}-{geom.engine}'
        if min_area > 1:
            tag += f'_minarea{min_area}'
        wpath = os.path.join(HERE, 'witnesses', f'hex{n}_defect{bound}_{tag}.json')
        kept = os.path.exists(wpath)        # a rerun may find another cover first: the file
        if not kept:                        # that is there is never replaced
            json.dump({'n': n, 'defect': max(areas) - min(areas), 'areas': areas,
                       'found_by': f'{geom.name} + {geom.engine}', 'pieces': pieces},
                      open(wpath, 'w'))
        print(f'  defect <= {bound}: ACHIEVED in window {m}..{m + bound}; {len(pieces)} pieces, '
              f'areas {areas} ({time.time() - tb:.1f}s)\n  witness: {os.path.relpath(wpath, HERE)}'
              + (' (already there, kept)' if kept else ''), flush=True)
        break
    print(f'TOTAL TIME {time.time() - t0:.1f}s', flush=True)


if __name__ == '__main__':
    main()
