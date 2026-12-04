#!/usr/bin/env python3
"""Independent re-verification of the side-3 claim: the minimum defect (écart) of a partition of
hex(3) into >= 2 pairwise non-congruent CONVEX polyiamonds is exactly 3, and no écart <= 2 exists.

This is a *second, independent* program. It shares no code with small_hex.py / count_sets*.py:
  - its own closure conditions for the convex-hexagon side-length signature,
  - its own area (shoelace) cross-checked against the closed form AND against raster cell counting,
  - its own canonical form (cell-set under the 12 hexagon symmetries, not the side-length tuple),
  - its own enumeration and its own feasibility engine (scipy.optimize.milp / HiGHS, not DFS).

Part A  enumerate all convex polyiamonds up to a max area, count them by area, and identify
        those that fit inside hex(3).
Part B  necessary condition: for every window {m, m+1, m+2}, can 54 be written as a sum of
        DISTINCT areas from the window (each area usable at most c(n) times)?
Part C  for the windows that survive B, prove by exact cover (ILP) that no tiling exists.

Geometry (axial coordinates, y up):
  cart(x, y) = (x + y/2, y * sqrt(3)/2)
  directions d0..d5 = (1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)
A convex lattice hexagon with side lengths a0..a5 (walking d0..d5) closes iff
  a0 + a5 == a2 + a3   and   a1 + a2 == a4 + a5.          (derived: sum a_k d_k == 0)
"""
import itertools, math, sys, json, os
import numpy as np
from scipy.sparse import lil_matrix
from scipy.optimize import milp, LinearConstraint, Bounds

H3 = math.sqrt(3) / 2
STEP = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]


def cart(x, y):
    return (x + y / 2, y * H3)


def tri_verts(a, b, up):
    if up:
        return [cart(a, b), cart(a + 1, b), cart(a, b + 1)]
    return [cart(a + 1, b), cart(a + 1, b + 1), cart(a, b + 1)]


def tri_centre(a, b, up):
    pts = tri_verts(a, b, up)
    return (sum(p[0] for p in pts) / 3, sum(p[1] for p in pts) / 3)


# ---- point-in-convex-polygon (strict), polygon expected counter-clockwise ----
def ccw(P):
    area = sum(P[i][0] * P[(i + 1) % len(P)][1] - P[(i + 1) % len(P)][0] * P[i][1]
               for i in range(len(P)))
    return P if area > 0 else P[::-1]


def inside(P, x, y):
    n = len(P)
    for i in range(n):
        (x1, y1), (x2, y2) = P[i], P[(i + 1) % n]
        if (x2 - x1) * (y - y1) - (y2 - y1) * (x - x1) <= 1e-9:
            return False
    return True


def shoelace(P):
    return abs(sum(P[i][0] * P[(i + 1) % len(P)][1] - P[(i + 1) % len(P)][0] * P[i][1]
                   for i in range(len(P)))) / 2


def unit_triangles(P):
    """Area in unit equilateral triangles (area / (sqrt(3)/4))."""
    return shoelace(P) * 4 / math.sqrt(3)


def lattice_vertices(a):
    """Axial (x, y) vertices of the convex lattice polygon with side lengths a0..a5."""
    p, out = (0, 0), []
    for k in range(6):
        if a[k]:
            out.append(p)
            p = (p[0] + a[k] * STEP[k][0], p[1] + a[k] * STEP[k][1])
    assert p == (0, 0), a
    return out


def polygon(a):
    """Cartesian vertices of the convex lattice polygon with side lengths a0..a5 (directions d0..d5)."""
    return ccw([cart(x, y) for x, y in lattice_vertices(a)])


def raster(a):
    """The polyiamond as a frozenset of (a, b, up) cells whose centre is inside the polygon."""
    P = polygon(a)
    L = lattice_vertices(a)
    amin = min(x for x, _ in L); amax = max(x for x, _ in L)
    bmin = min(y for _, y in L); bmax = max(y for _, y in L)
    cells = set()
    for b in range(bmin - 1, bmax + 2):
        for a in range(amin - 1, amax + 2):
            for up in (0, 1):
                cx, cy = tri_centre(a, b, up)
                if inside(P, cx, cy):
                    cells.add((a, b, up))
    return frozenset(cells)


# ---- D6 symmetries of the lattice (axial), acting on lattice points ----
rot = lambda p: (-p[1], p[0] + p[1])
refl = lambda p: (p[0] + p[1], -p[1])


def transform_cells(cells, f, r):
    """Apply reflection (if f) then r rotations to every cell; return a frozenset of (a,b,up).

    The transform is applied to each cell's three axial vertices, and the transformed cell is
    re-identified from those three vertices. This gives all 12 images {rot^r} U {rot^r o refl}.
    """
    T = set()
    for (a, b, up) in cells:
        pts = [(a, b), (a + 1, b), (a, b + 1)] if up else [(a + 1, b), (a + 1, b + 1), (a, b + 1)]
        Q = []
        for p in pts:
            q = p
            if f:
                q = refl(q)
            for _ in range(r):
                q = rot(q)
            Q.append(q)
        Q = sorted(Q)
        # identify the cell (a', b', up') whose three vertices are exactly Q
        found = None
        for (aa, bb, uu) in [(Q[0][0], Q[0][1], 1), (Q[0][0], Q[0][1] - 1, 0),
                             (Q[0][0] - 1, Q[0][1], 0), (Q[0][0] - 1, Q[0][1], 1)]:
            if uu:
                V = [(aa, bb), (aa + 1, bb), (aa, bb + 1)]
            else:
                V = [(aa + 1, bb), (aa + 1, bb + 1), (aa, bb + 1)]
            if sorted(V) == Q:
                found = (aa, bb, uu)
                break
        assert found is not None, Q
        T.add(found)
    return frozenset(T)


def all_orients(cells):
    """The 12 orientations of a cell-set (as frozensets, at their transformed positions)."""
    return [transform_cells(frozenset(cells), f, r) for f in (0, 1) for r in range(6)]


def canon_cells(cells):
    """Canonical form of a cell set under the 12 hexagon symmetries: min over transforms,
    each translated so min (a, b) is (0, 0)."""
    best = None
    for T in all_orients(cells):
        amin = min(t[0] for t in T); bmin = min(t[1] for t in T)
        key = tuple(sorted((a - amin, b - bmin, up) for (a, b, up) in T))
        if best is None or key < best:
            best = key
    return best


def closure_ok(a):
    return a[0] + a[5] == a[2] + a[3] and a[1] + a[2] == a[4] + a[5]


def tri_area_closed(a):
    """Closed-form area in unit triangles: big triangle minus three corners."""
    return (a[0] + a[1] + a[2]) ** 2 - a[0] ** 2 - a[2] ** 2 - a[4] ** 2


def enumerate_convex(max_area):
    """All convex polyiamonds of area 1..max_area (own enumeration, own area checks).
    Returns dict: area -> set of canonical cell-sets."""
    shapes = {}          # area -> set of canon_cells
    max_side = max_area   # a side of length L forces area >= 2L (thin parallelogram), so L <= area/2 < area
    seen_area_formula = {}
    for a0, a1, a2, a3 in itertools.product(range(max_side + 1), repeat=4):
        # solve a5, a4 from closure
        a5 = a2 + a3 - a0
        a4 = a0 + a1 - a3
        if a5 < 0 or a4 < 0:
            continue
        a = (a0, a1, a2, a3, a4, a5)
        if sum(1 for x in a if x) < 3:      # at least three sides -> genuine 2D polygon
            continue
        area_formula = tri_area_closed(a)
        if not (1 <= area_formula <= max_area):
            continue
        P = polygon(a)
        area_shoelace = unit_triangles(P)
        assert abs(area_shoelace - area_formula) < 1e-6, (a, area_formula, area_shoelace)
        cells = raster(a)
        assert len(cells) == area_formula, (a, area_formula, len(cells), area_shoelace)
        c = canon_cells(cells)
        shapes.setdefault(area_formula, set()).add(c)
    return shapes


def hex_cells(n):
    """The 6 n^2 unit-triangle cells of the regular hexagon of side n.

    The board is the convex lattice hexagon with side-length signature (n,)*6, exactly
    the target shape used by small_hex.py (re-derived here with this file's own walk).
    """
    P = polygon((n,) * 6)
    L = lattice_vertices((n,) * 6)
    amin = min(x for x, _ in L); amax = max(x for x, _ in L)
    bmin = min(y for _, y in L); bmax = max(y for _, y in L)
    cells = set()
    for b in range(bmin - 1, bmax + 2):
        for a in range(amin - 1, amax + 2):
            for up in (0, 1):
                cx, cy = tri_centre(a, b, up)
                if inside(P, cx, cy):
                    cells.add((a, b, up))
    assert len(cells) == 6 * n * n, len(cells)
    return frozenset(cells)


def fits(cells, board):
    """True if the shape (any of its 12 orientations) fits inside the board under translation."""
    if not cells:
        return False
    ba = [t[0] for t in board]; bb = [t[1] for t in board]
    bmin_a, bmax_a = min(ba), max(ba)
    bmin_b, bmax_b = min(bb), max(bb)
    for ori in all_orients(cells):
        sa = [t[0] for t in ori]; sb = [t[1] for t in ori]
        smin_a, smax_a = min(sa), max(sa)
        smin_b, smax_b = min(sb), max(sb)
        for da in range(bmin_a - smax_a, bmax_a - smin_a + 1):
            for db in range(bmin_b - smax_b, bmax_b - smin_b + 1):
                if frozenset((a + da, b + db, up) for (a, b, up) in ori) <= board:
                    return True
    return False


def placements_of(shapes_in_window, board):
    """All valid placements (shape, frozenset-of-cells) of the given shapes inside the board.

    A placement is a shape in one of its 12 orientations, translated so every cell is in the board.
    """
    placements = []
    ba = [t[0] for t in board]; bb = [t[1] for t in board]
    bmin_a, bmax_a = min(ba), max(ba)
    bmin_b, bmax_b = min(bb), max(bb)
    for shape in shapes_in_window:
        cs = frozenset(shape)
        for ori in all_orients(cs):
            sa = [t[0] for t in ori]; sb = [t[1] for t in ori]
            smin_a, smax_a = min(sa), max(sa)
            smin_b, smax_b = min(sb), max(sb)
            for da in range(bmin_a - smax_a, bmax_a - smin_a + 1):
                for db in range(bmin_b - smax_b, bmax_b - smin_b + 1):
                    cov = frozenset((a + da, b + db, up) for (a, b, up) in ori)
                    if cov <= board:
                        placements.append((shape, cov))
    return placements


def ilp_no_cover(placements, board):
    """Return True iff there is NO exact cover of `board` by a subset of `placements` using
    >= 2 placements and each distinct shape at most once (pairwise non-congruent pieces).

    Variables x_p (binary). Constraints:
      - every board cell covered exactly once,
      - each shape used at most once,
      - at least two pieces.
    Engine: scipy.optimize.milp (HiGHS), not DFS.
    """
    board_cells = sorted(board)
    cell_idx = {c: i for i, c in enumerate(board_cells)}
    shape_set = sorted({p[0] for p in placements})
    shape_idx = {s: i for i, s in enumerate(shape_set)}
    n = len(placements)
    m = len(board_cells)
    ns = len(shape_set)
    rows = m + ns + 1
    A = lil_matrix((rows, n))
    lb = np.full(rows, -np.inf)
    ub = np.full(rows, np.inf)
    for r in range(m):
        lb[r] = ub[r] = 1.0
    for j in range(ns):
        r = m + j
        ub[r] = 1.0
    r = m + ns
    lb[r] = 2.0
    for p_idx, (shape, cov) in enumerate(placements):
        for c in cov:
            A[cell_idx[c], p_idx] = 1
        A[m + shape_idx[shape], p_idx] = 1
        A[m + ns, p_idx] = 1
    res = milp(
        c=np.zeros(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(A.tocsr(), lb, ub),
        options={"disp": False},
    )
    # status: 0 optimal (feasible for a zero objective), 2 infeasible
    return res.status == 2


def main():
    MAX_AREA = 54
    shapes = enumerate_convex(MAX_AREA)
    counts = {n: len(v) for n, v in sorted(shapes.items())}
    print("== Part A: convex polyiamonds by area (own enumeration) ==")
    for n in range(1, 16):
        print(f"  area {n:2d}: {counts.get(n, 0)}")
    print("  ...")
    print(f"  total distinct convex polyiamonds of area <= {MAX_AREA}: "
          f"{sum(counts.values())} (across {len(counts)} areas)")

    # sanity: match the known independent counts 1..10
    known = {1: 1, 2: 1, 3: 1, 4: 2, 5: 1, 6: 2, 7: 2, 8: 3, 9: 2, 10: 2}
    for n, k in known.items():
        assert counts.get(n, 0) == k, (n, counts.get(n, 0), k)
    print("  [ok] convex counts 1..10 match the grow-cell independent enumeration")

    # ---------- usable pieces by area (fits in hex(3), area < 54) ----------
    board3 = hex_cells(3)
    usable_by_area = {}
    for area in shapes:
        if area >= 6 * 3 * 3:
            continue
        usable_by_area[area] = [c for c in shapes[area] if fits(c, board3)]
    fit3 = [c for area in sorted(usable_by_area) for c in usable_by_area[area]]
    print(f"  convex polyiamonds usable as pieces (area < 54) that fit in hex(3): {len(fit3)} (expected 64)")
    assert len(fit3) == 64, len(fit3)
    fit_count = {area: len(v) for area, v in usable_by_area.items()}

    # ---------- Part B: necessary condition on the multiset of areas ----------
    print("\n== Part B: area-multiset necessary condition for écart <= 2 ==")
    feasible = {}
    for m in range(1, MAX_AREA + 1):
        win = [m, m + 1, m + 2]
        caps = {n: fit_count.get(n, 0) for n in win}
        sols = []
        for xm in range(0, caps[m] + 1):
            for xm1 in range(0, caps[m + 1] + 1):
                rest = 54 - xm * m - xm1 * (m + 1)
                if rest % (m + 2) == 0:
                    xm2 = rest // (m + 2)
                    if 0 <= xm2 <= caps[m + 2] and (xm + xm1 + xm2) >= 2:
                        sols.append((xm, xm1, xm2))
        if sols:
            feasible[m] = sols
    if feasible:
        print("  windows that survive the area-sum test (need the full tiling check):")
        for m, sols in sorted(feasible.items()):
            print(f"    m={m} window {m}..{m+2}: {len(sols)} area-multisets, e.g. {sols[0]}")
    else:
        print("  NO window survives: écart <= 2 impossible by area count alone.")

    # ---------- Part C: independent exact-cover check (HiGHS MILP, not DFS) ----------
    print("\n== Part C: independent exact-cover check (HiGHS MILP) ==")
    no_cover_all = True
    for m in sorted(feasible):
        window_shapes = []
        for n in (m, m + 1, m + 2):
            window_shapes.extend(usable_by_area.get(n, []))
        placements = placements_of(window_shapes, board3)
        no_cover = ilp_no_cover(placements, board3)
        verdict = "NO exact cover" if no_cover else "exact cover EXISTS"
        print(f"  window {m}..{m+2}: {len(window_shapes)} shapes, {len(placements)} placements -> {verdict}")
        if not no_cover:
            no_cover_all = False

    print()
    if no_cover_all:
        print("  CONCLUSION: no écart <= 2 partition of hex(3) exists (independent MILP check).")
    else:
        print("  WARNING: a window admitted an exact cover; écart <= 2 would be possible.")

    # ---------- Part D: independently verify the recorded écart=3 solutions ----------
    print("\n== Part D: verify the recorded écart=3 solutions ==")
    all_shapes = set()
    for area in shapes:
        all_shapes.update(shapes[area])
    sol_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "sets_hex3_3.json")
    if os.path.exists(sol_path):
        data = json.load(open(sol_path))
        for idx, (areas, pieces) in enumerate(data):
            pieces = [frozenset(tuple(c) for c in p) for p in pieces]
            union = set().union(*pieces)
            disjoint = sum(len(p) for p in pieces) == len(union)
            covers = union == set(board3)
            convex = all(canon_cells(p) in all_shapes for p in pieces)
            distinct = len({canon_cells(p) for p in pieces}) == len(pieces)
            multiset_ok = sorted(len(p) for p in pieces) == sorted(areas)
            ecart = max(len(p) for p in pieces) - min(len(p) for p in pieces)
            print(f"  solution {idx}: pieces={len(pieces)} disjoint={disjoint} covers={covers} "
                  f"convex={convex} distinct={distinct} areas_ok={multiset_ok} écart={ecart}")
            assert disjoint and covers and convex and distinct and multiset_ok and ecart == 3
        print("  [ok] recorded écart=3 solutions are valid (7 convex, pairwise non-congruent pieces tiling hex(3)).")
    else:
        print("  (sets_hex3_3.json not found; skipping explicit solution check)")

    return shapes, board3, feasible


if __name__ == "__main__":
    main()
