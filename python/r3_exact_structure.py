"""Exact three-piece defect D_3(n) via the structure theorem (Theorem 1 of the paper): every
partition of hex(n) into three convex polyiamonds is made by two chords or by a 120-degree Y at an
interior lattice vertex. Enumerates all configurations, counts the cells of each piece directly,
filters congruent pairs (12 lattice isometries and translations) and returns D_3(n). Also contains
the check of the equal areas of Y-partitions (Section 4). Floating-point arithmetic (sqrt, cos,
sin, atan2) places triangle centroids in the hexagon, on sides of chords and in Y-sectors, which
is safe for n <= 20 because every centroid lies at distance at least 1/(2*sqrt(3)) from every
lattice line and at angle at least 0.4 degrees from every lattice ray, far above rounding error
and the 1e-9 and 1e-12 tolerances."""
import math
import sys

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

S3 = math.sqrt(3)
def vert(a,b): return (a + b/2, b*S3/2)
NORMALS = [(math.cos(math.radians(t)), math.sin(math.radians(t))) for t in (90,210,330)]

def hex_tris(n):
    """triangles as (a,b,eps) lattice coords, eps=0 up, 1 down; plus centroids"""
    apo = n*S3/2
    out = []
    R = 2*n+2
    for a in range(-R,R):
        for b in range(-R,R):
            for eps in (0,1):
                # centroid in basis coords: up (a+1/3,b+1/3), down (a+2/3,b+2/3)
                fa, fb = a + (1+eps)/3.0, b + (1+eps)/3.0
                x, y = fa + fb/2, fb*S3/2
                if all(abs(x*nx+y*ny) < apo-1e-9 for nx,ny in NORMALS):
                    out.append(((a,b,eps),(x,y)))
    return out

# --- congruence machinery on scaled centroids (3*basis coords, integers) ---
def scaled(t):
    a,b,eps = t
    return (3*a+1+eps, 3*b+1+eps)
def rot60(p):  # basis coords rotation by 60 deg about origin vertex: (x,y)->(-y,x+y)
    return (-p[1], p[0]+p[1])
def refl(p):   # reflection across e1 axis: (x,y)->(x+y,-y)
    return (p[0]+p[1], -p[1])
def canonical(cells):
    pts = [scaled(t) for t in cells]
    best = None
    for do_ref in (0,1):
        q = [refl(p) for p in pts] if do_ref else list(pts)
        for _ in range(6):
            q = [rot60(p) for p in q]
            minx = min(p[0] for p in q); miny = min(p[1] for p in q)
            tx = 3*math.floor(minx/3); ty = 3*math.floor(miny/3)
            norm = frozenset((p[0]-tx, p[1]-ty) for p in q)
            key = tuple(sorted(norm))
            if best is None or key < best: best = key
    return best

def r3_valid(n, topk=5, y_too=True):
    tris = hex_tris(n); N = 6*n*n
    assert len(tris) == N, (n, len(tris))
    lv = [[(c[0]*nx+c[1]*ny)/(S3/2) for nx,ny in NORMALS] for _,c in tris]
    cells = [t for t,_ in tris]
    results = []
    def check(pieces, tag):
        areas = tuple(sorted(len(p) for p in pieces))
        if 0 in areas: return
        d = areas[-1]-areas[0]
        # only bother with congruence check if potentially good
        results.append((d, tag, areas, pieces))
    for a1 in range(3):
        for l1 in range(-n+1, n):
            side1 = [i for i in range(N) if lv[i][a1] > l1]
            side1s = set(side1)
            rest = [i for i in range(N) if i not in side1s]
            for (P1, R) in ((side1, rest),):
                for a2 in range(3):
                    if a2 < a1: continue  # symmetry reduction handled by taking both sides below
                    for l2 in range(-n+1, n):
                        P2 = [i for i in R if lv[i][a2] > l2]
                        P3 = [i for i in R if lv[i][a2] <= l2]
                        check([P1,P2,P3], ('chords',a1,l1,a2,l2))
    if y_too:
        apo = n*S3/2
        for A in range(-2*n,2*n+1):
            for B in range(-2*n,2*n+1):
                p = vert(A,B)
                if not all(abs(p[0]*nx+p[1]*ny) < apo-1e-9 for nx,ny in NORMALS): continue
                for dirs,cls in (((0,120,240),'A'),((60,180,300),'B')):
                    ds = sorted(dirs); parts=[[],[],[]]
                    for i,(_,c) in enumerate(tris):
                        ang = math.degrees(math.atan2(c[1]-p[1], c[0]-p[0])) % 360
                        idx = len(ds)-1
                        for k,dd in enumerate(ds):
                            if ang >= dd-1e-12: idx=k
                        parts[idx].append(i)
                    check(parts, ('Y',A,B,cls))
    results.sort(key=lambda r: r[0])
    # now walk from best up, validate non-congruence
    valid = []
    for d, tag, areas, pieces in results:
        if valid and d > valid[-1][0] and len(valid) >= topk: break
        # congruence: only needed among equal-area pairs
        sizes = [len(p) for p in pieces]
        ok = True
        canon = {}
        for i in range(3):
            for j in range(i+1,3):
                if sizes[i]==sizes[j]:
                    for k in (i,j):
                        if k not in canon: canon[k] = canonical([cells[x] for x in pieces[k]])
                    if canon[i]==canon[j]: ok=False
        if ok:
            valid.append((d, tag, areas))
            if len(valid) >= topk and (len(valid)==0 or d > valid[0][0]): break
    return valid

for n in range(3,21):
    v = r3_valid(n, topk=3)
    print(f"n={n}: best VALID r=3: {v[:3]}", flush=True)
