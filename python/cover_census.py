"""Exact-cover census of the partitions of a region into r convex polyiamonds, assuming nothing about their
form (Table 5 of the paper uses the modes hex2 and hex3, that is r = 2 and r = 3).
Regions: 'hex' = Hex(n), 'half' = Hex(n) ∩ {z2 >= 0}.  Pieces = every convex polyiamond
(= box ∩ region, deduplicated by triangle set).  Exact cover by exactly r pieces, each
unordered partition generated once (deterministic lowest uncovered triangle).
Modes:
  python3 cover_census.py hexR N       -> r=R census of Hex(n) for any R (hex2, hex3: Table 5 of the paper)
  python3 cover_census.py hex4 N       -> r=4 census of Hex(n), F/YY/TY/PW, n=2..N
  python3 cover_census.py hex5 N       -> r=5 census of Hex(n), total + (B, vertex patterns), n=2..N
  python3 cover_census.py half N       -> equal-area 3-partitions of H+ for n=1..N
Exact integer arithmetic only; no import from the other programs of this repository.
"""
import sys, json, time
from itertools import permutations
from collections import Counter

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

def triangles(region, n):
    ts = []
    for a in range(-n, n):
        for b in range(-n, n):
            for s in (-1, -2):
                c = s - a - b
                if -n <= c <= n - 1 and (region == 'hex' or b >= 0):
                    ts.append((a, b, c))
    return ts

def placements(ts, n):
    """all distinct nonempty sets box ∩ region, as bitmasks -> (L,U) of the generating box"""
    idx = {t: i for i, t in enumerate(ts)}
    rows = [{} for _ in range(3)]
    for i in range(3):
        for a in range(-n, n):
            rows[i][a] = sum(1 << idx[t] for t in ts if t[i] == a)
    ints = [[] for _ in range(3)]
    for i in range(3):
        for l in range(-n, n):
            m = 0
            for u in range(l + 1, n + 1):
                m |= rows[i][u - 1]
                ints[i].append((m, l, u))
    out = {}
    for m0, l0, u0 in ints[0]:
        for m1, l1, u1 in ints[1]:
            m01 = m0 & m1
            if not m01: continue
            for m2, l2, u2 in ints[2]:
                m = m01 & m2
                if m and m not in out:
                    out[m] = ((l0, l1, l2), (u0, u1, u2))
    return out

def covers(ts, ps, r):
    full = (1 << len(ts)) - 1
    bycell = [[] for _ in ts]
    for m in ps:
        b = m
        while b:
            low = b & -b; b ^= low
            bycell[low.bit_length() - 1].append(m)
    def dfs(free, k, chosen):
        if k == 1:
            if free in ps: yield chosen + [free]
            return
        low = free & -free
        for m in bycell[low.bit_length() - 1]:
            if m & ~free == 0:
                yield from dfs(free ^ m, k - 1, chosen + [m])
    yield from dfs(full, r, [])

def tight(ts, mask):
    L = [10**9]*3; U = [-10**9]*3
    b = mask
    while b:
        low = b & -b; b ^= low
        t = ts[low.bit_length() - 1]
        for i in range(3):
            if t[i] < L[i]: L[i] = t[i]
            if t[i] + 1 > U[i]: U[i] = t[i] + 1
    return tuple(L), tuple(U)

def canon(box):
    """congruence class of a convex polyiamond = its tight box modulo D6 and lattice translation"""
    L, U = box; best = None
    for perm in permutations(range(3)):
        for eps in (1, -1):
            if eps == 1:
                L2 = [L[perm[j]] for j in range(3)]; U2 = [U[perm[j]] for j in range(3)]
            else:
                L2 = [-U[perm[j]] for j in range(3)]; U2 = [-L[perm[j]] for j in range(3)]
            t = (-L2[0], -L2[1], L2[0] + L2[1])
            key = (tuple(a + b for a, b in zip(L2, t)), tuple(a + b for a, b in zip(U2, t)))
            if best is None or key < best: best = key
    return best

def point_masks(ts, region, n):
    """for every lattice point of the region: bitmask of the (<=6) region triangles around it; interior/boundary flag"""
    idx = {t: i for i, t in enumerate(ts)}
    pts = {}
    for t in ts:
        a, b, c = t
        if a + b + c == -1: corners = [(a + 1, b, c), (a, b + 1, c), (a, b, c + 1)]
        else: corners = [(a, b + 1, c + 1), (a + 1, b, c + 1), (a + 1, b + 1, c)]
        for z in corners:
            pts[z] = pts.get(z, 0) | (1 << idx[t])
    out = {}
    for z, m in pts.items():
        onhex = max(abs(x) for x in z) == n
        interior = (not onhex) and (region == 'hex' or z[1] > 0)
        out[z] = (m, interior)
    return out

def analyse(ts, pm, n, region, pieces):
    """full chord?, B, interior vertex patterns (sorted tuple of sector counts per vertex)"""
    boxes = [tight(ts, m) for m in pieces]
    chord = False
    lines = [(i, c) for i in range(3) for c in range(-n + 1, n)]
    if region == 'half': lines = [(i, c) for (i, c) in lines if i != 1 or c >= 1]
    for i, c in lines:
        if all(U[i] <= c or L[i] >= c for L, U in boxes): chord = True; break
    B = 0; verts = []
    for z, (m, interior) in pm.items():
        cnts = [bin(m & p).count('1') for p in pieces]
        nz = [c for c in cnts if c]
        if interior:
            if len(nz) >= 3: verts.append(tuple(sorted(nz)))
        else:
            B += len(nz) - 1
    return chord, B, verts, boxes

PAT = {(2,2,2): 'Y', (1,2,3): 'T', (1,1,1,3): 'X4', (1,1,2,2): 'X4', (1,2,1,2): 'X4', (1,1,1,1,2): 'X5', (1,1,1,1,1,1): 'X6'}

def run_half(N):
    for n in range(1, N + 1):
        t0 = time.time()
        ts = triangles('half', n); ps = placements(ts, n); pm = point_masks(ts, 'half', n)
        full = (1 << len(ts)) - 1
        total = 0; equal = []; kinds = Counter()
        for part in covers(ts, ps, 3):
            total += 1
            chord, B, verts, boxes = analyse(ts, pm, n, 'half', part)
            kind = 'chords' if chord else ('Y' if verts == [(2,2,2)] else 'OTHER:' + str(verts))
            kinds[kind] += 1
            if all(bin(m).count('1') == n * n for m in part):
                keys = [canon(b) for b in boxes]
                descr = sum(1 for m in part if (full ^ m) in ps)   # pieces with convex complement = first-chord choices
                equal.append(dict(kind=kind, classes=len(set(keys)), descriptions=descr, boxes=boxes))
        summary = dict(n=n, all_3partitions=total, kinds=dict(kinds), equal_area_distinct=len(equal),
                       equal_area_descriptions=sum(e['descriptions'] for e in equal),
                       equal_area_kinds=dict(Counter(e['kind'] for e in equal)),
                       equal_area_classes=dict(Counter(e['classes'] for e in equal)),
                       equal_area_by_classes_and_descr={str(k): v for k, v in Counter((e["classes"], e["descriptions"]) for e in equal).items()},
                       seconds=round(time.time() - t0, 1))
        print(json.dumps(summary), flush=True)
        if n <= 4:
            for e in equal: print('   ', e['kind'], 'classes', e['classes'], 'descr', e['descriptions'], e['boxes'])

def run_hex(N, r):
    for n in range(2, N + 1):
        t0 = time.time()
        ts = triangles('hex', n); ps = placements(ts, n); pm = point_masks(ts, 'hex', n)
        total = 0; counts = Counter(); best = None
        for part in covers(ts, ps, r):
            total += 1
            chord, B, verts, boxes = analyse(ts, pm, n, 'hex', part)
            pats = sorted(PAT.get(v, 'UNKNOWN' + str(v)) for v in verts)
            degs = sum(len(v) - 2 for v in verts)
            assert B + degs == 2 * r - 2, (n, part, B, verts)
            if r == 4:
                name = 'F' if chord else {('Y','Y'): 'YY', ('T','Y'): 'TY', ('T','T','T'): 'PW'}.get(tuple(pats), 'UNEXPECTED' + str(pats))
            else:
                name = 'F' if chord else 'B=%d; vertices=%s' % (B, ','.join(pats))
            counts[name] += 1
            areas = [bin(m).count('1') for m in part]
            d = max(areas) - min(areas)
            if best is None or d < best:
                if len({canon(b) for b in boxes}) == r: best = d
        print(json.dumps(dict(n=n, r=r, total=total, counts=dict(sorted(counts.items(), key=lambda kv: -kv[1])), D_r=best, seconds=round(time.time() - t0, 1))), flush=True)

if __name__ == '__main__':
    mode = sys.argv[1]; N = int(sys.argv[2])
    if mode == 'half': run_half(N)
    elif mode == 'hex4': run_hex(N, 4)
    elif mode == 'hex5': run_hex(N, 5)
    elif mode.startswith('hex'): run_hex(N, int(mode[3:]))
