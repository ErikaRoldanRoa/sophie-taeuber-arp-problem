"""Validation of the exact Y-partition wedge-area formulas and defect bounds.

Claims validated (Propositions 4.2, 4.3 and 4.6 of the paper; see README.md):
  (V1) Triangle parametrization: unit triangles of Hex(n) <-> triples
       (m1,m2,m3), sum in {-1,-2}, m_i in [-n, n-1]; count 6n^2.
  (V2) Closed formulas for the three class-A wedge areas at any interior
       lattice apex y = (r1,r2,r3), r1+r2+r3=0:
         f1 = F(r2,r3), f2 = F(r3,r1), f3 = F(r1,r2),
         F(x,z) = 2(n-x)(n+z) - x^2*[x<0] - z^2*[z>0]
       against INDEPENDENT brute force: angle-sector classification of
       triangle centroids (atan2, Cartesian), mirroring the method of
       r3_exact_structure.py.  Exact match, per piece, all interior apexes.
  (V3) Class-B areas: f1B(y)=f3A(-y), f2B(y)=f1A(-y), f3B(y)=f2A(-y),
       against brute force with sectors [60,180),[180,300),[300,60).
  (V4) Half-plane characterization: triangle (m1,m2,m3) lies in wedge 1
       iff m2>=r2 and m3<=r3-1 (cyclic for the others); each hexagon
       triangle in exactly one wedge; matches angle classification.
  (V5) Defect bounds: spread(y) >= 3d(2n-d), d = max|r_i|; min over y!=O
       (both classes) = 6n-3 with the predicted 3+3 equality points;
       min over off-mirror y (all r_i != 0) = 12n-5 with the predicted
       6 equality points per class (n>=3); n=2 has no off-mirror apex.
  (V6) Mirror apexes give a congruent pair (canonical-form check with the
       12 lattice isometries + translations); the 12n-5 witnesses have
       pairwise non-congruent pieces (distinct areas).
  (V7) Corollary: D_3(n) >= min(ceil(3*delta_min/2), 12n-5)
       = ceil(3*delta_min/2) for 2<=n; checked against the exact D_3
       values of Table 1 of the paper (n=3..20), equality at n=11.

Run: python3 y_case_validation.py
"""
import math
import sys
from itertools import product

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

S3 = math.sqrt(3)

# ----------------------------------------------------------------------
# Hexagon triangles.  Lattice vertex (A,B) -> Cartesian A*u + B*v,
# u=(1,0), v=(1/2, S3/2).  Cube coords of a vertex: (A, B, -A-B).
# Up triangle at (a,b): vertices (a,b),(a+1,b),(a,b+1),  centroid (a+1/3,b+1/3)
# Down triangle at (a,b): vertices (a+1,b),(a,b+1),(a+1,b+1), centroid (a+2/3,b+2/3)
# m-triple: up (a,b,-a-b-1) [sum -1], down (a,b,-a-b-2) [sum -2].
# ----------------------------------------------------------------------

def cartAB(Af, Bf):
    return (Af + Bf / 2.0, Bf * S3 / 2.0)

def hex_triangles(n):
    tris = []
    R = 2 * n + 2
    for a in range(-R, R):
        for b in range(-R, R):
            for eps in (0, 1):  # 0 up, 1 down
                ca, cb = a + (1 + eps) / 3.0, b + (1 + eps) / 3.0
                z = (ca, cb, -ca - cb)
                inside_c = all(abs(t) < n - 1e-9 for t in z)
                m = (a, b, -a - b - 1 - eps)
                inside_m = all(-n <= mi <= n - 1 for mi in m)
                assert inside_c == inside_m, (n, a, b, eps)   # (V1) consistency
                if inside_m:
                    tris.append(((a, b, eps), m, cartAB(ca, cb)))
    assert len(tris) == 6 * n * n, (n, len(tris))             # (V1) count
    return tris

# ---------------------------- closed formulas -------------------------

def F(n, x, z):
    return 2 * (n - x) * (n + z) - (x * x if x < 0 else 0) - (z * z if z > 0 else 0)

def fA_formula(n, r):
    r1, r2, r3 = r
    return (F(n, r2, r3), F(n, r3, r1), F(n, r1, r2))

def fB_formula(n, r):
    m = (-r[0], -r[1], -r[2])
    g = fA_formula(n, m)
    return (g[2], g[0], g[1])   # f1B(y)=f3A(-y), f2B=f1A(-y), f3B=f2A(-y)

# ------------------------- brute force (independent) ------------------

def sector_index(ang, bounds):
    """bounds ascending like [0,120,240]; returns sector index of ang in
    [b0,b1),[b1,b2),[b2,b0+360)."""
    a = ang % 360.0
    if a < bounds[0]:
        a += 360.0
    for i in range(2, -1, -1):
        if a >= bounds[i] - 1e-12:
            return i
    raise AssertionError

def brute_areas(n, tris, rA, rB, bounds):
    yx, yy = cartAB(rA, rB)
    counts = [0, 0, 0]
    cells = [[], [], []]
    for (cell, m, (cx, cy)) in tris:
        ang = math.degrees(math.atan2(cy - yy, cx - yx)) % 360.0
        # guard: never near a sector boundary
        assert min(abs((ang - bb + 180) % 360 - 180) for bb in bounds) > 1e-6
        i = sector_index(ang, bounds)
        counts[i] += 1
        cells[i].append(cell)
    return tuple(counts), cells

# ---------------- half-plane membership (V4) --------------------------

def halfplane_index(m, r):
    hits = []
    if m[1] >= r[1] and m[2] <= r[2] - 1: hits.append(0)
    if m[0] <= r[0] - 1 and m[2] >= r[2]: hits.append(1)
    if m[1] <= r[1] - 1 and m[0] >= r[0]: hits.append(2)
    assert len(hits) == 1, (m, r, hits)
    return hits[0]

# ---------------- congruence machinery (12 isometries + transl) -------

def scaled_centroid(cell):
    a, b, eps = cell
    return (3 * a + 1 + eps, 3 * b + 1 + eps)

def rot60(p):  return (-p[1], p[0] + p[1])
def refl(p):   return (p[0] + p[1], -p[1])

def canonical(cells):
    pts = [scaled_centroid(c) for c in cells]
    best = None
    for do_ref in (0, 1):
        q = [refl(p) for p in pts] if do_ref else list(pts)
        for _ in range(6):
            q = [rot60(p) for p in q]
            minx = min(p[0] for p in q); miny = min(p[1] for p in q)
            tx = 3 * (minx // 3); ty = 3 * (miny // 3)
            key = tuple(sorted((p[0] - tx, p[1] - ty) for p in q))
            if best is None or key < best:
                best = key
    return best

# ------------------------------ main ----------------------------------

D3_TABLE = {3: 8, 4: 5, 5: 9, 6: 12, 7: 9, 8: 20, 9: 25, 10: 23, 11: 3,
            12: 21, 13: 43, 14: 36, 15: 19, 16: 24, 17: 39, 18: 28,
            19: 48, 20: 50}

def interior_apexes(n):
    out = []
    for A in range(-(n - 1), n):
        for B in range(-(n - 1), n):
            r = (A, B, -A - B)
            if max(abs(t) for t in r) <= n - 1:
                out.append(r)
    return out

def run(nmin=2, nmax=8, congruence_ns=(3, 4, 5)):
    for n in range(nmin, nmax + 1):
        tris = hex_triangles(n)
        min_spread, argmin = None, []
        min_off, argmin_off = None, []
        for r in interior_apexes(n):
            rA, rB = r[0], r[1]
            fA = fA_formula(n, r)
            fB = fB_formula(n, r)
            bA, cellsA = brute_areas(n, tris, rA, rB, [0, 120, 240])
            bB, cellsB = brute_areas(n, tris, rA, rB, [60, 180, 300])
            assert bA == fA, (n, r, bA, fA)          # (V2)
            assert bB == fB, (n, r, bB, fB)          # (V3)
            assert sum(fA) == 6 * n * n and sum(fB) == 6 * n * n
            # (V4): half-plane classification == angle classification
            for (cell, m, (cx, cy)) in tris:
                yx, yy = cartAB(rA, rB)
                ang = math.degrees(math.atan2(cy - yy, cx - yx)) % 360.0
                assert halfplane_index(m, r) == sector_index(ang, [0, 120, 240])
            if r == (0, 0, 0):
                assert fA == (2 * n * n,) * 3 and fB == (2 * n * n,) * 3
                continue
            d = max(abs(t) for t in r)
            for cls, f, cells in (('A', fA, cellsA), ('B', fB, cellsB)):
                sp = max(f) - min(f)
                assert sp >= 3 * d * (2 * n - d), (n, r, cls, sp)   # (V5) distance bound
                if min_spread is None or sp < min_spread:
                    min_spread, argmin = sp, []
                if sp == min_spread:
                    argmin.append((r, cls))
                if all(t != 0 for t in r):
                    if min_off is None or sp < min_off:
                        min_off, argmin_off = sp, []
                    if sp == min_off:
                        argmin_off.append((r, cls))
            # (V6) congruent pair at on-mirror apexes (class A), sample n's
            if n in congruence_ns and any(t == 0 for t in r):
                zi = [i for i in range(3) if r[i] == 0]
                assert len(zi) == 1
                pair = {1: (0, 2), 0: (1, 2), 2: (0, 1)}[zi[0]]
                i, j = pair
                assert len(cellsA[i]) == len(cellsA[j]), (n, r, fA)
                assert canonical(cellsA[i]) == canonical(cellsA[j]), (n, r, pair)
        # (V5) global minima + equality sets
        assert min_spread == 6 * n - 3, (n, min_spread)
        expectA = {(0, 1, -1), (-1, 0, 1), (1, -1, 0)}
        got = {(r, c) for r, c in argmin}
        expected = {(r, 'A') for r in expectA} | \
                   {(tuple(-t for t in r), 'B') for r in expectA}
        assert got == expected, (n, sorted(got))
        if n == 2:
            assert min_off is None    # no off-mirror interior apex
        else:
            assert min_off == 12 * n - 5, (n, min_off)
            ring2 = {(1, 1, -2), (-2, 1, 1), (1, -2, 1),
                     (2, -1, -1), (-1, 2, -1), (-1, -1, 2)}
            expected_off = {(r, c) for r in ring2 for c in 'AB'}
            assert {(r, c) for r, c in argmin_off} == expected_off, (n, sorted(argmin_off))
            # (V6) witness admissible: distinct areas => pairwise non-congruent
            fw = fA_formula(n, (1, 1, -2))
            assert len(set(fw)) == 3, (n, fw)
            assert fw == (2*n*n - 6*n + 4, 2*n*n + 6*n - 1, 2*n*n - 3), (n, fw)
        print(f"n={n}: formulas exact on {len(interior_apexes(n))} apexes x 2 classes; "
              f"min Y-spread {min_spread} (=6n-3), "
              f"min off-mirror {min_off} (={'12n-5' if n>2 else 'none'})")

    # (V7) corollary vs exact D_3 table
    for n in range(2, 21):
        dmin = min(abs(x * x - 3 * n * n) for x in range(n + 1, 2 * n))
        chord = math.ceil(3 * dmin / 2)
        bound = min(chord, 12 * n - 5)
        assert bound == chord, (n, chord, 12 * n - 5)   # chord term always binds
        if n in D3_TABLE:
            assert bound <= D3_TABLE[n], (n, bound, D3_TABLE[n])
        print(f"n={n:2d}: delta_min={dmin:3d}  bound=ceil(3*delta_min/2)={bound:3d}"
              + (f"  D3={D3_TABLE[n]:3d}{'  TIGHT' if D3_TABLE.get(n)==bound else ''}"
                 if n in D3_TABLE else ""))

if __name__ == "__main__":
    run()
    print("ALL CHECKS PASSED")
