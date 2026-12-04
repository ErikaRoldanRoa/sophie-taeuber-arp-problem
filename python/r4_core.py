"""r4_core.py -- geometry core for the r=4 (four-piece) perfect-partition problem.

Reuses the triangle model of y_case_validation.py (axial (A,B), cube z=(A,B,-A-B),
unit triangles <-> triples m=(m1,m2,m3) with sum in {-1,-2}, m_i in [-n,n-1]).

Adds, for arbitrary convex partitions:
  * triangle edge-adjacency,
  * flood-fill of pieces given a set of "wall" edges (interfaces),
  * an EXACT convexity test for a polyiamond given as a set of triangles
    (integer shear map (A,B)->(2A+B,B) preserves convexity; a polyiamond is
     convex  <=>  hull area (shoelace) == number of triangles),
  * canonical form under D6 + translation for non-congruence tests.

Everything is exact integer arithmetic (no floats in the decision paths).
"""
import sys
from itertools import combinations

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

# ---------------------------------------------------------------- triangles
# up   (a,b): axial vertices (a,b),(a+1,b),(a,b+1)       m=(a,b,-a-b-1)  sum -1
# down (a,b): axial vertices (a+1,b),(a,b+1),(a+1,b+1)   m=(a,b,-a-b-2)  sum -2

def _verts(cell):
    a, b, eps = cell
    if eps == 0:
        return frozenset({(a, b), (a + 1, b), (a, b + 1)})
    return frozenset({(a + 1, b), (a, b + 1), (a + 1, b + 1)})

def _mtriple(cell):
    a, b, eps = cell
    return (a, b, -a - b - 1 - eps)

def hex_triangles(n):
    """List of cells (a,b,eps); eps 0 up / 1 down. Order is canonical."""
    tris = []
    for a in range(-n, n):
        for b in range(-n, n):
            for eps in (0, 1):
                m = (a, b, -a - b - 1 - eps)
                if all(-n <= mi <= n - 1 for mi in m):
                    tris.append((a, b, eps))
    assert len(tris) == 6 * n * n, (n, len(tris))
    return tris

# ---------------------------------------------------------------- adjacency
def adjacency(tris):
    """Return (index_of, nbrs) where nbrs[i] = list of (j, edge) for triangles
    j sharing an edge with i.  edge is a frozenset of the two shared vertices."""
    idx = {c: i for i, c in enumerate(tris)}
    edge_map = {}
    for i, c in enumerate(tris):
        vs = _verts(c)
        for e in combinations(sorted(vs), 2):
            edge_map.setdefault(frozenset(e), []).append(i)
    nbrs = [[] for _ in tris]
    for e, lst in edge_map.items():
        if len(lst) == 2:
            i, j = lst
            nbrs[i].append((j, e))
            nbrs[j].append((i, e))
    return idx, nbrs

# ---------------------------------------------------------------- flood fill
def components(tris, nbrs, is_wall):
    """Connected components of the triangle graph, cutting edges e with
    is_wall(e)=True.  Returns list of lists of triangle indices."""
    N = len(tris)
    seen = [False] * N
    comps = []
    for s in range(N):
        if seen[s]:
            continue
        stack = [s]; seen[s] = True; comp = []
        while stack:
            i = stack.pop(); comp.append(i)
            for (j, e) in nbrs[i]:
                if not seen[j] and not is_wall(e):
                    seen[j] = True; stack.append(j)
        comps.append(comp)
    return comps

# ---------------------------------------------------------------- convex test
def _shear(p):            # (A,B) -> (2A+B, B); linear, det 2, preserves convexity
    return (2 * p[0] + p[1], p[1])

def _hull(points):
    pts = sorted(set(points))
    if len(pts) <= 2:
        return pts
    def cross(o, a, b):
        return (a[0]-o[0])*(b[1]-o[1]) - (a[1]-o[1])*(b[0]-o[0])
    lower = []
    for p in pts:
        while len(lower) >= 2 and cross(lower[-2], lower[-1], p) <= 0:
            lower.pop()
        lower.append(p)
    upper = []
    for p in reversed(pts):
        while len(upper) >= 2 and cross(upper[-2], upper[-1], p) <= 0:
            upper.pop()
        upper.append(p)
    return lower[:-1] + upper[:-1]

def _polyarea2(poly):     # twice the shoelace area (integer)
    s = 0
    for i in range(len(poly)):
        x1, y1 = poly[i]; x2, y2 = poly[(i + 1) % len(poly)]
        s += x1 * y2 - x2 * y1
    return abs(s)

def is_convex_piece(tris, comp):
    """comp = list of triangle indices.  A polyiamond is geometrically convex
    iff (shear-)hull area == number of triangles (each unit triangle has area 1
    in the shear coords).  Exact integer test."""
    pts = []
    for i in comp:
        for v in _verts(tris[i]):
            pts.append(_shear(v))
    hull = _hull(pts)
    return _polyarea2(hull) == 2 * len(comp)   # area = #triangles ; *2 both sides

# ---------------------------------------------------------------- congruence
def _scaled_centroid(cell):
    a, b, eps = cell
    return (3 * a + 1 + eps, 3 * b + 1 + eps)   # integer, in cube-ish coords

def _rot60(p):  return (-p[1], p[0] + p[1])
def _refl(p):   return (p[0] + p[1], -p[1])

def canonical(tris, comp):
    pts0 = [_scaled_centroid(tris[i]) for i in comp]
    best = None
    for do_ref in (0, 1):
        q = [_refl(p) for p in pts0] if do_ref else list(pts0)
        for _ in range(6):
            q = [_rot60(p) for p in q]
            mnx = min(p[0] for p in q); mny = min(p[1] for p in q)
            key = tuple(sorted((p[0]-mnx, p[1]-mny) for p in q))
            if best is None or key < best:
                best = key
    return best

def pairwise_noncongruent(tris, comps):
    keys = [canonical(tris, c) for c in comps]
    return len(set(keys)) == len(keys)

# ---------------------------------------------------------------- self-test
if __name__ == "__main__":
    for n in (1, 2, 3, 4):
        tris = hex_triangles(n)
        idx, nbrs = adjacency(tris)
        # whole hexagon is one convex piece
        assert is_convex_piece(tris, list(range(len(tris))))
        comps = components(tris, nbrs, lambda e: False)
        assert len(comps) == 1 and len(comps[0]) == 6 * n * n
        print(f"n={n}: {6*n*n} triangles, hexagon convex & connected OK")
    print("r4_core self-test PASSED")
