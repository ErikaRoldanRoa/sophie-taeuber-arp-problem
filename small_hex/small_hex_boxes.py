#!/usr/bin/env python3
"""Exact minimum defect of hex(n) for small n, by exhaustive search. Integers only.

    python3 small_hex_boxes.py N [N ...] [--all] [--out DIR]
    python3 small_hex_boxes.py --no-window N | --check FILE N | --check-cube FILE

For each side N: the minimum of (largest area - smallest area) over all partitions of the
regular hexagon hex(N) into at least two pairwise non-congruent convex polyiamonds, with a
witness. With --all it also lists every optimal partition (up to the 12 symmetries of the
hexagon). --no-window N recomputes the minimum of hex(N) by one unrestricted search, with no
area windows and no arithmetic precondition (about a minute for N = 5; it validates the window
method). --check FILE N verifies a witness file written by another program, --check-cube FILE
a witness written by hexdefect.py.

MODEL (the cube coordinates of the paper, Section "Quantifying the Y-case").
A point is z = (z1, z2, z3) with z1 + z2 + z3 = 0. The lattice lines are {z_i in Z}. A unit
triangle is an integer triple m = (m1, m2, m3) with m1 + m2 + m3 in {-1, -2}; it occupies
{m_i <= z_i <= m_i + 1}. hex(N) = {max |z_i| <= N} has the 6 N^2 cells with -N <= m_i <= N-1.

PIECES. A convex polyiamond P is a convex polygon whose sides lie on lattice lines, so it is
the intersection of the half-planes of its sides, each of the form z_i <= c or z_i >= c with c
an integer. Hence P = {l_i <= z_i <= h_i, i = 1, 2, 3} with l_i = min_P z_i, h_i = max_P z_i:
a convex polyiamond is exactly a coordinate box, and its cells are the triples with
l_i <= m_i <= h_i - 1. The convex polyiamonds contained in hex(N) are therefore obtained, each
exactly once, from the boxes with -N <= l_i < h_i <= N whose six bounds are all attained
("tight"); no walk, no orientation, no translation, no rasterisation is needed.

CONGRUENCE. The 12 isometries of the lattice fixing the origin are the signed permutations
z -> e * (z_p(1), z_p(2), z_p(3)), e = +1 or -1, p a permutation; with the translations they
are all the isometries of the lattice. On tight boxes: a translation adds t (t1+t2+t3 = 0) to
l and h, a permutation permutes the coordinates, and e = -1 sends (l, h) to (-h, -l). So the
widths w_i = h_i - l_i and sigma = l1 + l2 + l3 are translation invariants, and the class of
a piece is the minimum of (w_p, sigma or -sigma - w1 - w2 - w3) over the 12 choices. The
program also computes the class by brute force on the cells (12 images, translated, sorted)
and checks that the two classifications coincide.

SEARCH. A partition of defect <= B whose smallest piece has area m uses only pieces with area
in the window [m, m + B], at most one per congruence class. For B = 0, 1, 2, ... and every m,
the program decides by exhaustive backtracking (bitmasks; branch on the lowest uncovered cell,
which must be the lowest cell of the piece that covers it) whether hex(N) has an exact cover
by pieces of the window, at most one per class. Before searching a window it discards those
where 6 N^2 is not a sum of areas of the window with at most c pieces of each area, c being
the number of classes of that area that fit in hex(N) (a necessary condition). The first B
with a cover is the minimum defect. A piece of area 6 N^2 is the whole hexagon and is never
used, so every cover has at least two pieces.
"""
import itertools
import json
import sys
import time

PERMS = list(itertools.permutations(range(3)))

if not __debug__:
    raise SystemExit('run without -O: the checks of this program are assert statements')


# ----------------------------------------------------------------------------- board
def hex_cells(n):
    """Cells of hex(n) in a row-by-row order (rows = strips of constant m2)."""
    cells = [(m1, m2, s - m1 - m2)
             for m2 in range(-n, n) for m1 in range(-n, n) for s in (-1, -2)
             if -n <= s - m1 - m2 <= n - 1]
    assert len(cells) == 6 * n * n and len(set(cells)) == len(cells)
    return cells


# ---------------------------------------------------------------------------- pieces
def box_cells(l, h):
    return [(m1, m2, s - m1 - m2)
            for m1 in range(l[0], h[0]) for m2 in range(l[1], h[1]) for s in (-1, -2)
            if l[2] <= s - m1 - m2 <= h[2] - 1]


def is_tight(l, h):
    """Every bound of the box is attained by a point of {l <= z <= h, z1 + z2 + z3 = 0}."""
    for i in range(3):
        j, k = (i + 1) % 3, (i + 2) % 3
        if not (l[j] + l[k] <= -h[i] <= h[j] + h[k]):      # some point has z_i = h_i
            return False
        if not (l[j] + l[k] <= -l[i] <= h[j] + h[k]):      # some point has z_i = l_i
            return False
    return True


def side_tuple(l, h, cells):
    """Side lengths in cyclic order. The side on z_i = h_i is made of the edges of the
    down-triangles (sum -2) with m_i = h_i - 1; the side on z_i = l_i of the edges of the
    up-triangles (sum -1) with m_i = l_i. The outward normals turn by 60 degrees in the
    order +1, -3, +2, -1, +3, -2."""
    up = lambda i: sum(1 for m in cells if sum(m) == -1 and m[i] == l[i])
    dn = lambda i: sum(1 for m in cells if sum(m) == -2 and m[i] == h[i] - 1)
    return (dn(0), up(2), dn(1), up(0), dn(2), up(1))


def canon_tuple(t):
    """Lexicographically smallest of the 12 cyclic shifts and reversals of a side tuple."""
    return min(min(t[s:] + t[:s], (t[s:] + t[:s])[::-1]) for s in range(6))


def tuple_area(t):
    """Big triangle minus three corners."""
    return (t[0] + t[1] + t[2]) ** 2 - t[0] ** 2 - t[2] ** 2 - t[4] ** 2


def class_key(l, h):
    w = [h[i] - l[i] for i in range(3)]
    s = sum(l)
    return min(min((w[p[0]], w[p[1]], w[p[2]], s), (w[p[0]], w[p[1]], w[p[2]], -s - sum(w)))
               for p in PERMS)


def brute_key(cells):
    """Class of a cell set by brute force: 12 images, each translated so that the smallest
    m1 and the smallest m2 are 0 (the translation then fixes m3), sorted; smallest wins."""
    best = None
    for p in PERMS:
        for neg in (False, True):
            img = [(m[p[0]], m[p[1]], m[p[2]]) for m in cells]
            if neg:                                        # z -> -z sends cell m to -m - (1,1,1)
                img = [(-a - 1, -b - 1, -c - 1) for a, b, c in img]
            a0 = min(c[0] for c in img)
            b0 = min(c[1] for c in img)
            key = tuple(sorted((a - a0, b - b0, c + a0 + b0) for a, b, c in img))
            if best is None or key < best:
                best = key
    return best


class Board:
    def __init__(self, n, verbose=True, brute_every=1):
        t0 = time.time()
        self.n = n
        self.cells = hex_cells(n)
        self.total = len(self.cells)
        self.index = {m: i for i, m in enumerate(self.cells)}
        self.full = (1 << self.total) - 1
        self.pieces = []                # (mask, area, class id, l, h)
        seen = {}
        keys = {}
        brute = {}
        rng = range(-n, n + 1)
        for l1, h1, l2, h2, l3, h3 in itertools.product(rng, repeat=6):
            if not (l1 < h1 and l2 < h2 and l3 < h3):
                continue
            l, h = (l1, l2, l3), (h1, h2, h3)
            if not is_tight(l, h):
                continue
            cs = box_cells(l, h)
            if not cs:
                continue
            mask = 0
            for m in cs:
                mask |= 1 << self.index[m]
            assert mask not in seen, ('two tight boxes, one region', l, h, seen[mask])
            seen[mask] = (l, h)
            t = side_tuple(l, h, cs)
            assert t[0] + t[1] == t[3] + t[4] and t[1] + t[2] == t[4] + t[5], (l, h, t)
            assert tuple_area(t) == len(cs), (l, h, t, len(cs))
            if len(cs) == self.total:
                continue                                   # the whole hexagon is not a piece
            k = class_key(l, h)
            if k not in keys:
                keys[k] = len(keys)
                b = brute_key(cs)
                assert b not in brute, ('two box classes, one brute class', k)
                brute[b] = keys[k]
            self.pieces.append((mask, len(cs), keys[k], l, h))
        # the two classifications coincide on every placed piece (every brute_every-th one
        # when brute_every > 1; hexdefect.py uses that for n >= 8, where the full check is slow)
        for mask, area, cid, l, h in self.pieces[::brute_every]:
            assert brute[brute_key(box_cells(l, h))] == cid, (l, h)
        self.nclasses = len(keys)
        self.class_area = {}
        self.class_tuple = {}
        for mask, area, cid, l, h in self.pieces:
            t = canon_tuple(side_tuple(l, h, box_cells(l, h)))
            assert self.class_tuple.setdefault(cid, t) == t and self.class_area.setdefault(cid, area) == area
        assert len(set(self.class_tuple.values())) == self.nclasses     # tuples separate classes
        self.count_by_area = {}
        for cid, a in self.class_area.items():
            self.count_by_area[a] = self.count_by_area.get(a, 0) + 1
        if verbose:
            print(f'hex({n}): {self.total} cells; {len(self.pieces)} convex polyiamonds placed '
                  f'inside, in {self.nclasses} congruence classes ({time.time() - t0:.1f}s)',
                  flush=True)

    # ------------------------------------------------------------------ arithmetic
    def area_sum_possible(self, lo, hi):
        """6 n^2 = sum of areas a in [lo, hi], at most count_by_area[a] pieces of area a."""
        reach = {0}
        for a in range(lo, hi + 1):
            c = self.count_by_area.get(a, 0)
            new = set()
            for r in reach:
                for x in range(c + 1):
                    if r + x * a > self.total:
                        break
                    new.add(r + x * a)
            reach = new
        return self.total in reach

    # ---------------------------------------------------------------------- search
    def covers(self, lo, hi, want_all=False, limit=None):
        """Exact covers of the board by pieces with area in [lo, hi], one per class at most.
        Returns (list of covers, nodes). A cover is a tuple of piece indices."""
        by_low = [[] for _ in range(self.total)]
        for idx, (mask, area, cid, l, h) in enumerate(self.pieces):
            if lo <= area <= hi:
                by_low[(mask & -mask).bit_length() - 1].append((mask, 1 << cid, idx))
        full, out, nodes = self.full, [], [0]
        stack = []

        def rec(covered, used):
            nodes[0] += 1
            if covered == full:
                out.append(tuple(stack))
                return not want_all or (limit is not None and len(out) >= limit)
            free = ~covered & full
            c = (free & -free).bit_length() - 1
            for mask, cbit, idx in by_low[c]:
                if mask & covered or cbit & used:
                    continue
                stack.append(idx)
                stop = rec(covered | mask, used | cbit)
                stack.pop()
                if stop:
                    return True
            return False

        rec(0, 0)
        return out, nodes[0]

    def describe(self, cover):
        ps = [self.pieces[i] for i in cover]
        return sorted((p[1], self.class_tuple[p[2]]) for p in ps)

    def verify(self, masks):
        """Independent check of a partition given as cell masks: exact cover, every piece a
        box (convex), classes pairwise different (brute-force keys), at least two pieces."""
        assert len(masks) >= 2
        union = 0
        for mk in masks:
            assert mk and not (mk & union), 'overlap'
            union |= mk
        assert union == self.full, 'not a cover'
        keys = []
        for mk in masks:
            cs = [self.cells[i] for i in range(self.total) if mk >> i & 1]
            l = tuple(min(m[i] for m in cs) for i in range(3))
            h = tuple(max(m[i] for m in cs) + 1 for i in range(3))
            assert sorted(box_cells(l, h)) == sorted(cs), 'piece is not convex'
            keys.append(brute_key(cs))
        assert len(set(keys)) == len(keys), 'two congruent pieces'
        areas = sorted(bin(mk).count('1') for mk in masks)
        return areas

    def symmetries(self):
        """The 12 symmetries of the hexagon as permutations of cell indices."""
        maps = []
        for p in PERMS:
            for neg in (False, True):
                def f(m):
                    q = (m[p[0]], m[p[1]], m[p[2]])
                    return (-q[0] - 1, -q[1] - 1, -q[2] - 1) if neg else q
                maps.append([self.index[f(m)] for m in self.cells])
        return maps


def remap(mask, perm):
    out = 0
    i = 0
    while mask:
        if mask & 1:
            out |= 1 << perm[i]
        mask >>= 1
        i += 1
    return out


# ------------------------------------------------------------------------------ runs
def minimum_defect(n, list_all=False, out_dir=None):
    B = Board(n)
    t0 = time.time()
    result = None
    for defect in range(0, B.total):
        skipped = searched = nodes = 0
        hits = []
        tried = []
        for m in range(1, B.total):
            if not B.area_sum_possible(m, m + defect):
                skipped += 1
                continue
            searched += 1
            tried.append(m)
            cov, nd = B.covers(m, m + defect)
            nodes += nd
            if cov:
                hits.append((m, cov[0]))
                break
        if not hits:
            print(f'  defect <= {defect}: IMPOSSIBLE ({skipped} windows excluded by the area sum, '
                  f'{searched} searched exhaustively, {nodes} nodes)', flush=True)
            print(f'      windows searched, by smallest area: {tried}', flush=True)
            continue
        m, cover = hits[0]
        masks = [B.pieces[i][0] for i in cover]
        areas = B.verify(masks)
        assert max(areas) - min(areas) == defect
        print(f'  defect <= {defect}: ACHIEVED in window {m}..{m + defect}; {len(cover)} pieces, '
              f'areas {areas}', flush=True)
        for a, t in B.describe(cover):
            print(f'      area {a:3d}  sides {t}')
        result = (defect, areas, cover)
        break
    defect, areas, cover = result
    print(f'  ==> minimum defect of hex({n}) = {defect}   ({time.time() - t0:.1f}s)', flush=True)
    if out_dir:
        data = {'n': n, 'defect': defect, 'areas': areas,
                'pieces': [{'area': B.pieces[i][1], 'sides': list(B.class_tuple[B.pieces[i][2]]),
                            'box_low': list(B.pieces[i][3]), 'box_high': list(B.pieces[i][4])}
                           for i in cover]}
        path = f'{out_dir}/witness_hex{n}_defect{defect}.json'
        json.dump(data, open(path, 'w'), indent=1)
        print(f'  witness written to {path}')
    if list_all:
        reps = all_optimal(B, defect)
        if out_dir:
            path = f'{out_dir}/hex{n}_all_optimal.json'
            json.dump({'n': n, 'defect': defect, 'partitions': [
                [[list(B.cells[i]) for i in range(B.total) if mk >> i & 1]
                 for mk in sorted(part)] for part in reps]}, open(path, 'w'))
            print(f'  the {len(reps)} optimal partitions written to {path}')
    return defect, areas


def all_optimal(B, defect):
    """Every partition of defect exactly `defect` (the minimum), up to the 12 symmetries."""
    t0 = time.time()
    found = set()
    for m in range(1, B.total):
        if not B.area_sum_possible(m, m + defect):
            continue
        cov, nd = B.covers(m, m + defect, want_all=True)
        for c in cov:
            areas = [B.pieces[i][1] for i in c]
            if max(areas) - min(areas) == defect and min(areas) == m:
                found.add(frozenset(B.pieces[i][0] for i in c))
    maps = B.symmetries()
    seen, reps = set(), []
    for part in sorted(found, key=sorted):
        if part in seen:
            continue
        orbit = {frozenset(remap(mk, f) for mk in part) for f in maps}
        assert orbit <= found
        seen |= orbit
        reps.append(part)
    mask_piece = {p[0]: p for p in B.pieces}
    sets = {}
    for part in reps:
        key = frozenset(mask_piece[mk][2] for mk in part)
        sets.setdefault(key, []).append(part)
    print(f'  all partitions of defect {defect}: {len(found)} as placed, {len(reps)} up to the '
          f'symmetries of the hexagon, {len(sets)} different sets of pieces '
          f'({time.time() - t0:.1f}s)')
    for key, parts in sorted(sets.items(), key=lambda kv: sorted(B.class_area[c] for c in kv[0])):
        desc = sorted((B.class_area[c], B.class_tuple[c]) for c in key)
        print(f'    {len(key)} pieces, areas {[a for a, _ in desc]}, '
              f'{len(parts)} arrangement(s) up to symmetry')
        for a, t in desc:
            print(f'        area {a:3d}  sides {t}')
    return reps


def no_window(n):
    """Validation of the window method: for B = 0, 1, 2, ... one search over ALL partitions
    whose areas stay within a spread of B, with no window and no area-sum test."""
    B = Board(n, verbose=False)
    t0 = time.time()
    by_low = [[] for _ in range(B.total)]
    for mask, area, cid, l, h in B.pieces:
        by_low[(mask & -mask).bit_length() - 1].append((mask, 1 << cid, area))
    stack = []
    for bound in range(0, B.total):
        nodes = [0]

        def rec(covered, used, lo, hi):
            nodes[0] += 1
            if covered == B.full:
                return True
            free = ~covered & B.full
            c = (free & -free).bit_length() - 1
            for mask, cbit, area in by_low[c]:
                if mask & covered or cbit & used:
                    continue
                nlo, nhi = min(lo, area), max(hi, area)
                if nhi - nlo > bound:
                    continue
                stack.append(area)
                if rec(covered | mask, used | cbit, nlo, nhi):
                    return True
                stack.pop()
            return False

        if rec(0, 0, B.total, 0):
            print(f'hex({n}), no window, no area-sum test: spread <= {bound} ACHIEVED, areas '
                  f'{sorted(stack)} ({nodes[0]} nodes, {time.time() - t0:.1f}s)', flush=True)
            return bound
        print(f'hex({n}), no window, no area-sum test: spread <= {bound} impossible '
              f'({nodes[0]} nodes, {time.time() - t0:.1f}s)', flush=True)


def check_file(path, n):
    """Verify a witness written by the walk-based programs: a list [[areas, pieces]], a piece
    being a list of cells (a, b, up) in axial coordinates, up = 1 for the triangle
    (a,b),(a+1,b),(a,b+1) and 0 for (a+1,b),(a+1,b+1),(a,b+1). In cube coordinates this is
    the cell m = (a, b, -a-b-2+up)."""
    B = Board(n, verbose=False)
    for areas, pieces in json.load(open(path)):
        cube = [[(a, b, -a - b - 2 + up) for a, b, up in p] for p in pieces]
        allc = [m for p in cube for m in p]
        lo = [min(m[i] for m in allc) for i in range(3)]
        hi = [max(m[i] for m in allc) + 1 for i in range(3)]
        assert all(hi[i] - lo[i] == 2 * n for i in range(3)), 'the union is not a hexagon of side n'
        t = [-(lo[i] + hi[i]) // 2 for i in range(3)]
        assert sum(t) == 0 and all(lo[i] + t[i] == -n for i in range(3))
        masks = []
        for p in cube:
            mk = 0
            for m in p:
                mk |= 1 << B.index[(m[0] + t[0], m[1] + t[1], m[2] + t[2])]
            assert bin(mk).count('1') == len(p), 'repeated cell inside a piece'
            masks.append(mk)
        got = B.verify(masks)
        assert got == sorted(areas), (got, areas)
        mask_piece = {p[0]: p for p in B.pieces}
        print(f'{path}: {len(masks)} pieces, areas {got}, defect {max(got) - min(got)}: exact '
              f'cover of hex({n}), every piece convex, pairwise non-congruent')
        for mk in sorted(masks, key=lambda x: (mask_piece[x][1], B.class_tuple[mask_piece[x][2]])):
            p = mask_piece[mk]
            print(f'      area {p[1]:3d}  sides {B.class_tuple[p[2]]}')


def check_cube(path):
    """Verify a witness written by hexdefect.py: {"n": N, "pieces": [[cell, ...], ...]} with
    cells in cube coordinates, the hexagon possibly translated. Needs no enumeration: exact
    cover of the 6 N^2 cells, every piece equal to the box of its own bounds (convex), and
    brute-force keys pairwise different (non-congruent)."""
    data = json.load(open(path))
    if 'partitions' in data:                   # hexN_all_optimal.json: every partition in turn
        seen = set()
        for k, part in enumerate(data['partitions']):
            got = _check_cube_one(f'{path} [{k}]', data['n'], part, quiet=True)
            assert max(got) - min(got) == data['defect']
            seen.add(frozenset(frozenset(tuple(m) for m in p) for p in part))
        assert len(seen) == len(data['partitions'])
        print(f'{path}: hex({data["n"]}), {len(seen)} partition(s) of defect '
              f'{data["defect"]}, pairwise different, each an exact cover by convex, pairwise non-congruent pieces')
        return
    _check_cube_one(path, data['n'], data['pieces'])


def _check_cube_one(path, n, raw, quiet=False):
    board = set(hex_cells(n))
    pieces = [[tuple(m) for m in p] for p in raw]
    allc = [m for p in pieces for m in p]
    assert all(sum(m) in (-1, -2) for m in allc)
    lo = [min(m[i] for m in allc) for i in range(3)]
    hi = [max(m[i] for m in allc) + 1 for i in range(3)]
    assert all(hi[i] - lo[i] == 2 * n for i in range(3)), 'the union is not a hexagon of side n'
    t = [-n - lo[i] for i in range(3)]
    assert sum(t) == 0
    pieces = [[(m[0] + t[0], m[1] + t[1], m[2] + t[2]) for m in p] for p in pieces]
    allc = [m for p in pieces for m in p]
    assert len(allc) == len(set(allc)) == 6 * n * n and set(allc) == board, 'not an exact cover'
    assert len(pieces) >= 2
    keys, desc = [], []
    for p in pieces:
        l = tuple(min(m[i] for m in p) for i in range(3))
        h = tuple(max(m[i] for m in p) + 1 for i in range(3))
        assert sorted(box_cells(l, h)) == sorted(p), 'a piece is not convex'
        keys.append(brute_key(p))
        desc.append((len(p), canon_tuple(side_tuple(l, h, p))))
    assert len(set(keys)) == len(keys), 'two congruent pieces'
    assert len(set(desc)) == len(desc)
    got = sorted(len(p) for p in pieces)
    if quiet:
        return got
    print(f'{path}: hex({n}), {len(pieces)} pieces, areas {got}, defect {max(got) - min(got)}: '
          f'exact cover, every piece convex, pairwise non-congruent')
    for a, tup in sorted(desc):
        print(f'      area {a:3d}  sides {tup}')
    return got


if __name__ == '__main__':
    args = sys.argv[1:]
    if '--check-cube' in args:
        check_cube(args[args.index('--check-cube') + 1])
        sys.exit(0)
    if '--check' in args:
        i = args.index('--check')
        check_file(args[i + 1], int(args[i + 2]))
        sys.exit(0)
    if '--no-window' in args:
        i = args.index('--no-window')
        no_window(int(args[i + 1]))
        sys.exit(0)
    list_all = '--all' in args
    out_dir = None
    if '--out' in args:
        i = args.index('--out')
        out_dir = args[i + 1]
        del args[i:i + 2]
    t0 = time.time()
    res = {}
    for a in args:
        if a.startswith('--'):
            continue
        res[int(a)] = minimum_defect(int(a), list_all, out_dir)
        print()
    print('SUMMARY')
    for n, (d, areas) in res.items():
        print(f'  hex({n}): minimum defect {d}; witness areas {areas}')
    print(f'TOTAL TIME {time.time() - t0:.1f}s')
