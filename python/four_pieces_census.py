"""four_pieces_census.py n  -- enumeration and classification of all partitions of hex(n) into exactly
four convex polyiamonds (Lemma 3.1 and Proposition 7.1 of the paper).

From r4_core.py it takes the cells of hex(n) and their adjacency, the convexity test and the canonical form of
a piece under the 12 lattice symmetries; the enumeration and the classification are its own.

Pieces: every convex polyiamond is {L_i <= m_i <= U_i-1} in cube triangle coords (convex polygon with
edges in the 3 lattice directions = intersection of 6 half-planes z_i >= L_i, z_i <= U_i).  All boxes
with -n <= L_i < U_i <= n are generated and deduplicated by triangle bitmask.
Exact cover: each piece is indexed by its LOWEST triangle; the search always covers the lowest
uncovered triangle, so every unordered 4-partition is generated exactly once.
Classifier: interface edges; interior vertex angle patterns from the 6 sectors around a lattice point;
full-chord test on every lattice line; boundary ray-ends B; enclosed pieces; ray tracing to build the
network graph; strict geometric tests for types F / YY / TY / PW.  Anything else -> OTHER (printed).
Master identity B + sum(deg-2) = 6 verified for every partition.
"""
import os, sys, time
from collections import Counter

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))   # r4_core.py sits beside this file
from r4_core import hex_triangles, adjacency, is_convex_piece, canonical

DIRS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]   # axial, 0,60,...,300 degrees

def cube(v):
    return (v[0], v[1], -v[0] - v[1])

def in_hex(v, n):
    return max(abs(c) for c in cube(v)) <= n

def interior(v, n):
    return max(abs(c) for c in cube(v)) < n

def sectors_at(v):
    """The 6 cells around axial vertex v in cyclic order: sector k spans angles [60k, 60k+60].
    Ray k (direction DIRS[k]) separates sector k-1 and sector k."""
    A, B = v
    return [(A, B, 0), (A - 1, B, 1), (A - 1, B, 0), (A - 1, B - 1, 1), (A, B - 1, 0), (A, B - 1, 1)]

def build_pieces(n, tris, ms):
    N = len(tris)
    coord = [dict() for _ in range(3)]
    for i in range(3):
        for L in range(-n, n):
            for U in range(L + 1, n + 1):
                mask = 0
                for t, m in enumerate(ms):
                    if L <= m[i] <= U - 1:
                        mask |= 1 << t
                coord[i][(L, U)] = mask
    pieces = {}
    for k1, m1 in coord[0].items():
        for k2, m2 in coord[1].items():
            m12 = m1 & m2
            if not m12:
                continue
            for k3, m3 in coord[2].items():
                mask = m12 & m3
                if mask and mask not in pieces:
                    pieces[mask] = (k1, k2, k3)
    return pieces

def enumerate_4partitions(N, pieces):
    full = (1 << N) - 1
    by_low = [[] for _ in range(N)]
    for mask in pieces:
        by_low[(mask & -mask).bit_length() - 1].append(mask)
    pset = pieces
    out = []
    def rec(cov, chosen, depth):
        if depth == 3:
            R = full ^ cov
            if R and R in pset:
                out.append(chosen + [R])
            return
        rem = full ^ cov
        if not rem:
            return
        t = (rem & -rem).bit_length() - 1
        for p in by_low[t]:
            if p & cov == 0:
                rec(cov | p, chosen + [p], depth + 1)
    rec(0, [], 0)
    return out

class Geometry:
    def __init__(self, n):
        self.n = n
        self.tris = hex_triangles(n)
        self.idx, self.nbrs = adjacency(self.tris)
        self.N = len(self.tris)
        self.ms = [(a, b, -a - b - 1 - eps) for (a, b, eps) in self.tris]
        # lattice vertices in Hex
        vs = set()
        for (a, b, eps) in self.tris:
            for v in ((a, b), (a + 1, b), (a, b + 1), (a + 1, b + 1)):
                if in_hex(v, n):
                    vs.add(v)
        self.verts = sorted(vs)
        self.int_verts = [v for v in self.verts if interior(v, n)]
        self.bd_verts = [v for v in self.verts if not interior(v, n)]
        assert len(self.int_verts) == 3 * n * n - 3 * n + 1
        assert len(self.bd_verts) == 6 * n
        # all lattice edges inside Hex (as frozensets) and which triangles share them
        self.edge_tris = {}
        for i, (a, b, eps) in enumerate(self.tris):
            V = [(a, b), (a + 1, b), (a, b + 1)] if eps == 0 else [(a + 1, b), (a, b + 1), (a + 1, b + 1)]
            for x in range(3):
                for y in range(x + 1, 3):
                    self.edge_tris.setdefault(frozenset((V[x], V[y])), []).append(i)
        self.tri_has_bd_edge = [False] * self.N
        for e, lst in self.edge_tris.items():
            if len(lst) == 1:
                self.tri_has_bd_edge[lst[0]] = True
        # lines: list of edge lists
        self.lines = []
        for c in range(-n + 1, n):
            for i in range(3):
                edges = []
                for v in self.verts:
                    if cube(v)[i] != c:
                        continue
                    d = {0: (0, 1), 1: (1, 0), 2: (1, -1)}[i]
                    w = (v[0] + d[0], v[1] + d[1])
                    if in_hex(w, n):
                        assert cube(w)[i] == c
                        edges.append(frozenset((v, w)))
                assert len(edges) == 2 * n - abs(c), (i, c, len(edges))
                self.lines.append(((i, c), edges))
        # sector cells per vertex (index or -1 if outside)
        self.sector_idx = {v: [self.idx.get(c, -1) for c in sectors_at(v)] for v in self.verts}
        for v in self.int_verts:
            assert all(s >= 0 for s in self.sector_idx[v])

    def classify(self, parts):
        """parts: list of 4 bitmasks.  Returns (type, info)."""
        n, N = self.n, self.N
        pid = [-1] * N
        for j, p in enumerate(parts):
            m = p
            while m:
                low = m & -m
                pid[low.bit_length() - 1] = j
                m ^= low
        assert all(x >= 0 for x in pid)
        # interface edges
        E = set()
        for e, lst in self.edge_tris.items():
            if len(lst) == 2 and pid[lst[0]] != pid[lst[1]]:
                E.add(e)
        # interior vertex analysis
        vinfo = {}       # v -> (degree, rays list (k's), runs cyclic list of (pid, len) starting at a ray)
        sum_deg_minus_2 = 0
        for v in self.int_verts:
            seq = [pid[s] for s in self.sector_idx[v]]
            rays = [k for k in range(6) if seq[k - 1] != seq[k]]
            deg = len(rays)
            if deg == 0:
                continue
            assert deg >= 2
            # contiguity: number of distinct pieces == number of runs
            assert len(set(seq)) == deg, (v, seq)
            # ray k present iff edge (v, v+DIRS[k]) is an interface edge -- consistency of E with sectors
            for k in range(6):
                w = (v[0] + DIRS[k][0], v[1] + DIRS[k][1])
                assert (frozenset((v, w)) in E) == (k in rays), (v, k)
            if deg == 2:
                assert (rays[1] - rays[0]) == 3, ("bend at degree-2 interior point", v, seq)   # Lemma 3.1
                continue
            runs = []
            k0 = rays[0]
            for r in range(deg):
                ka = rays[r]; kb = rays[(r + 1) % deg]
                length = (kb - ka) % 6 or 6
                runs.append((seq[ka], length, ka))     # run occupies sectors ka..ka+length-1, starts after ray ka
            vinfo[v] = (deg, rays, runs)
            sum_deg_minus_2 += deg - 2
        # boundary ray-ends
        B = 0
        for v in self.bd_verts:
            for k in range(6):
                w = (v[0] + DIRS[k][0], v[1] + DIRS[k][1])
                if frozenset((v, w)) in E:
                    B += 1
        identity_ok = (B + sum_deg_minus_2 == 6)
        # full chords
        chords = [key for key, edges in self.lines if all(e in E for e in edges)]
        # enclosed pieces
        enclosed = []
        for j, p in enumerate(parts):
            touches = False
            m = p
            while m:
                low = m & -m
                if self.tri_has_bd_edge[low.bit_length() - 1]:
                    touches = True; break
                m ^= low
            if not touches:
                enclosed.append(j)
        # ray tracing from interior vertices
        def trace(v, k):
            d = DIRS[k]; cur = v; length = 0
            while True:
                nxt = (cur[0] + d[0], cur[1] + d[1])
                assert frozenset((cur, nxt)) in E, ("trace stepped off the network", v, k, cur)
                cur = nxt; length += 1
                if not interior(cur, n):
                    return ('B', cur, length)
                if cur in vinfo:
                    return ('V', cur, length)
                # degree-2 point (straight, asserted above) -> continue
        pattern = {v: tuple(sorted(L for (_, L, _) in runs)) for v, (deg, rays, runs) in vinfo.items()}
        info = dict(B=B, S=sum_deg_minus_2, chords=chords, enclosed=enclosed,
                    patterns=sorted(pattern.values()), identity_ok=identity_ok)
        if chords:
            return 'F', info
        V = list(vinfo)
        if len(V) == 2 and all(pattern[v] == (2, 2, 2) for v in V) and not enclosed:
            y, y2 = V
            ends = {v: [trace(v, k) for k in vinfo[v][1]] for v in V}
            joined = sum(1 for (typ, w, L) in ends[y] if typ == 'V' and w == y2)
            joined2 = sum(1 for (typ, w, L) in ends[y2] if typ == 'V' and w == y)
            nb = sum(1 for v in V for (typ, w, L) in ends[v] if typ == 'B')
            if joined == 1 and joined2 == 1 and nb == 4 and B == 4:
                return 'YY', info
            return 'OTHER', dict(info, why='two Y not edge-joined', ends=ends)
        if len(V) == 2 and sorted(pattern[v] for v in V) == [(1, 2, 3), (2, 2, 2)] and not enclosed:
            yT = [v for v in V if pattern[v] == (1, 2, 3)][0]
            yY = [v for v in V if pattern[v] == (2, 2, 2)][0]
            deg, rays, runs = vinfo[yT]
            # straight line of the T: the two rays bounding the 3-run
            r3 = [ka for (p, L, ka) in runs if L == 3][0]
            straight = {r3, (r3 + 3) % 6}
            branch = [k for k in rays if k not in straight][0]
            endsY = [trace(yY, k) for k in vinfo[yY][1]]
            endsT = {k: trace(yT, k) for k in rays}
            # the edge y'y : from yY some ray reaches yT
            toT = [(k, L) for k, (typ, w, L) in zip(vinfo[yY][1], endsY) if typ == 'V' and w == yT]
            fromT = [k for k, (typ, w, L) in endsT.items() if typ == 'V' and w == yY]
            ok = (len(toT) == 1 and len(fromT) == 1 and fromT[0] in straight
                  and sum(1 for (typ, w, L) in endsY if typ == 'B') == 2
                  and all(endsT[k][0] == 'B' for k in rays if k != fromT[0]) and B == 4)
            if ok:
                k_edge = toT[0][1]
                # branch angle relative to the forward direction u = (fromT+3)%6
                u = (fromT[0] + 3) % 6
                ang = ((branch - u) % 6) * 60
                return 'TY', dict(info, k=k_edge, branch_angle=ang, yY=yY, yT=yT)
            return 'OTHER', dict(info, why='Y+T but not TY geometry', endsY=endsY, endsT=endsT)
        if len(V) == 3 and all(pattern[v] == (1, 2, 3) for v in V) and len(enclosed) == 1:
            j = enclosed[0]
            # corners of the enclosed piece: lattice points where it occupies exactly 1 or 2 sectors
            corners = {}
            for v in self.verts:
                cnt = sum(1 for s in self.sector_idx[v] if s >= 0 and pid[s] == j)
                if 0 < cnt < 3:
                    corners[v] = cnt
            is_tri = (len(corners) == 3 and all(c == 1 for c in corners.values()) and set(corners) == set(V))
            if is_tri:
                sides_extended = []
                ok = True
                for v in V:
                    deg, rays, runs = vinfo[v]
                    r3 = [ka for (p, L, ka) in runs if L == 3][0]
                    straight = [r3, (r3 + 3) % 6]
                    seq = [pid[s] for s in self.sector_idx[v]]
                    along = [k for k in straight if seq[k - 1] == j or seq[k] == j]   # ray along a side of the triangle
                    if len(along) != 1:
                        ok = False; break
                    kin = along[0]; kout = (kin + 3) % 6
                    typ, w, L = trace(v, kin)
                    if not (typ == 'V' and w in V):
                        ok = False; break
                    sides_extended.append(frozenset((v, w)))
                    typ2, w2, L2 = trace(v, kout)
                    if typ2 != 'B':
                        ok = False; break
                if ok and len(set(sides_extended)) == 3 and B == 3:
                    return 'PW', dict(info, side=[L for (_, L, _) in [trace(V[0], k) for k in vinfo[V[0]][1]] if True])
            return 'OTHER', dict(info, why='three T + enclosed but not pinwheel geometry', corners=corners)
        return 'OTHER', dict(info, why='unexpected vertex configuration', V=V)

def main():
    n = int(sys.argv[1])
    t0 = time.time()
    G = Geometry(n)
    pieces = build_pieces(n, G.tris, G.ms)
    print(f"n={n}: triangles={G.N} distinct convex pieces (boxes)={len(pieces)}  [{time.time()-t0:.1f}s]", flush=True)
    # sanity: every piece is convex & connected per r4_core (independent test), and the whole hexagon is a piece
    full = (1 << G.N) - 1
    assert full in pieces
    bad = 0
    for mask in pieces:
        comp = [i for i in range(G.N) if mask >> i & 1]
        if not is_convex_piece(G.tris, comp):
            bad += 1
    print(f"  r4_core convexity cross-check: {bad} non-convex boxes (expect 0)", flush=True)
    assert bad == 0
    parts = enumerate_4partitions(G.N, pieces)
    print(f"  convex 4-partitions: {len(parts)}  [{time.time()-t0:.1f}s]", flush=True)
    types = Counter(); ident_fail = 0; other = []
    Bdist = Counter(); ty_params = Counter(); eq_types = Counter(); perfect = []
    Q = 3 * n * n // 2 if n % 2 == 0 else None
    for P in parts:
        assert sum(P) == full and all(P[i] & P[j] == 0 for i in range(4) for j in range(i + 1, 4))
        typ, info = G.classify(P)
        types[typ] += 1
        Bdist[(typ, info['B'], info['S'])] += 1
        if not info['identity_ok']:
            ident_fail += 1
        if typ == 'TY':
            ty_params[(info['k'], info['branch_angle'])] += 1
        if typ == 'OTHER':
            other.append((P, info))
        if Q is not None and all(bin(p).count('1') == Q for p in P):
            eq_types[typ] += 1
            comps = [[i for i in range(G.N) if p >> i & 1] for p in P]
            keys = [canonical(G.tris, c) for c in comps]
            if len(set(keys)) == 4:
                perfect.append((P, typ))
    if Q is not None:
        print(f"  equal-area (all pieces area {Q}) partitions by type: {dict(eq_types)}; PERFECT (pairwise non-congruent): {len(perfect)}")
    print(f"  types: F={types['F']} YY={types['YY']} TY={types['TY']} PW={types['PW']} OTHER={types['OTHER']}")
    print(f"  master identity B + sum(deg-2) = 6 failures: {ident_fail}  (over {len(parts)} partitions)")
    print(f"  (type,B,sum(deg-2)) distribution: {dict(sorted(Bdist.items()))}")
    print(f"  TY (k, branch angle) distribution: {dict(sorted(ty_params.items()))}")
    for P, info in other[:20]:
        print("  REFUTATION CANDIDATE (partition outside F/YY/TY/PW):")
        for p in P:
            print("     piece:", [G.ms[i] for i in range(G.N) if p >> i & 1])
        print("     info:", info)
    print(f"  done [{time.time()-t0:.1f}s]")
    assert ident_fail == 0 and not other and not perfect, (n, ident_fail, len(other), len(perfect))

if __name__ == '__main__':
    main()
