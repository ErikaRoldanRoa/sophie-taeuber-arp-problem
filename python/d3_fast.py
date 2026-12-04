#!/usr/bin/env python3
"""Fast exact D_3(n) for the Taeuber-Arp hexagon problem.

Structure theorem (Theorem 1 of the paper): every 3-piece convex-polyiamond
partition of hex(n) is (i) two chords or (ii) a 120-degree Y at an interior lattice
vertex.  We enumerate all configs via integer strip coordinates and cumulative
histograms (O(1) area lookups), reduce by the D6 x central symmetry of the hexagon,
sort candidates by defect, and walk upward applying the congruence filter only to
equal-area pairs.  First valid candidate = D_3(n).

Coordinates: triangle (a,b,eps), eps=0 up / 1 down, vertices in lattice basis
u=(1,0), v=(1/2,sqrt3/2):  up (a,b),(a+1,b),(a,b+1); down (a+1,b),(a,b+1),(a+1,b+1).
hex(n) = { -n<=g_i<=n-1, i=1,2,3 } with g1=b, g2=a, g3=a+b+eps.  |hex(n)|=6n^2.
Chords in the three edge directions are exactly the thresholds g_i >= l.
Y-sectors at apex lattice vertex (p,q):
  class A (rays 0,120,240):  S1={g1>=q, g3>=p+q}, S2={g3<=p+q-1, g2<=p-1}, S3=rest
  (class B is the rho_180 image of class A, so class A over all apexes suffices).
Shifted coords G_i = g_i + n in [0, 2n-1].
"""
import numpy as np, json, time, sys, os

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

PUBLISHED = {n: v for n, v in zip(range(3, 21),
    [8, 5, 9, 12, 9, 20, 25, 23, 3, 21, 43, 36, 19, 24, 39, 28, 48, 50])}


def build(n):
    rng = np.arange(-n, n, dtype=np.int64)
    A, B = np.meshgrid(rng, rng, indexing='ij')
    A = A.ravel(); B = B.ravel(); S = A + B
    up = (S >= -n) & (S <= n - 1)
    dn = (S >= -n - 1) & (S <= n - 2)
    a = np.concatenate([A[up], A[dn]])
    b = np.concatenate([B[up], B[dn]])
    e = np.concatenate([np.zeros(int(up.sum()), np.int64),
                        np.ones(int(dn.sum()), np.int64)])
    G1 = b + n; G2 = a + n; G3 = a + b + e + n
    N = 6 * n * n
    assert a.size == N, (n, a.size)
    return a, b, e, G1, G2, G3, N


def canon(pts):
    """Canonical form of a cell set under the 12 lattice point ops + translation.
    pts: (k,2) int array of scaled centroids (3a+1+eps, 3b+1+eps).
    rot60 about a lattice vertex: (x,y)->(-y,x+y); reflection: (x,y)->(x+y,-y);
    lattice translations = multiples of 3 in scaled coords."""
    best = None
    refl = np.stack([pts[:, 0] + pts[:, 1], -pts[:, 1]], 1)
    for base in (pts, refl):
        q = base
        for _ in range(6):
            q = np.stack([-q[:, 1], q[:, 0] + q[:, 1]], 1)
            off = (q.min(0) // 3) * 3
            qq = q - off
            order = np.lexsort((qq[:, 1], qq[:, 0]))
            key = qq[order].tobytes()
            if best is None or key < best:
                best = key
    return best


def solve(n, per_l1=False):
    t0 = time.time()
    a, b, e, G1, G2, G3, N = build(n)
    G = [G1, G2, G3]
    twon = 2 * n
    C = [np.bincount(g, minlength=twon).cumsum() for g in G]  # C[d][x] = #{g_d<=x}

    def pairP(i, j):
        H = np.zeros((twon, twon), np.int64)
        np.add.at(H, (G[i], G[j]), 1)
        return H.cumsum(0).cumsum(1)  # P[x,y] = #{g_i<=x, g_j<=y}

    P01 = pairP(0, 1); P02 = pairP(0, 2); P12 = pairP(1, 2)

    KIND, U, V, D = [], [], [], []
    AREAS = []

    l = np.arange(1, twon, dtype=np.int64)

    # ---- parallel family (direction 0), unordered levels l2 < l1 ----
    Cm = C[0][l - 1]                      # #{g1 <= l-1}
    A1 = (N - Cm)[:, None] * np.ones_like(l)[None, :]
    A2 = Cm[:, None] - Cm[None, :]
    A3 = Cm[None, :] * np.ones_like(l)[:, None]
    ok = (l[None, :] < l[:, None])        # l2 < l1
    dmax = np.maximum(np.maximum(A1, A2), A3)
    dmin = np.minimum(np.minimum(A1, A2), A3)
    dd = dmax - dmin
    ii, jj = np.nonzero(ok)
    KIND.append(np.zeros(ii.size, np.int64)); U.append(l[ii]); V.append(l[jj])
    D.append(dd[ii, jj]); AREAS.append(np.stack([A1[ii, jj], A2[ii, jj], A3[ii, jj]], 1))

    # ---- transversal family: chord piece {g1>=l1}, cut {g2 >= l2} ----
    A1t = (N - C[0][l - 1])[:, None] * np.ones_like(l)[None, :]
    A3t = P01[np.ix_(l - 1, l - 1)]       # {g1<=l1-1, g2<=l2-1}
    A2t = C[0][l - 1][:, None] - A3t
    okt = (A2t > 0) & (A3t > 0)
    dmax = np.maximum(np.maximum(A1t, A2t), A3t)
    dmin = np.minimum(np.minimum(A1t, A2t), A3t)
    ddt = dmax - dmin
    ii, jj = np.nonzero(okt)
    KIND.append(np.ones(ii.size, np.int64)); U.append(l[ii]); V.append(l[jj])
    D.append(ddt[ii, jj]); AREAS.append(np.stack([A1t[ii, jj], A2t[ii, jj], A3t[ii, jj]], 1))

    # ---- Y family, class A: apex (p,q), PP=p+n, Q=q+n, R3=PP+Q-n all in [1,2n-1] ----
    PPg, Qg = np.meshgrid(l, l, indexing='ij')
    R3g = PPg + Qg - n
    okY = (R3g >= 1) & (R3g <= twon - 1)
    PPf = PPg[okY]; Qf = Qg[okY]; R3f = R3g[okY]
    # S1 = #{g1>=Q, g3>=R3} = N - C1[Q-1] - C3[R3-1] + P02[Q-1,R3-1]
    S1 = N - C[0][Qf - 1] - C[2][R3f - 1] + P02[Qf - 1, R3f - 1]
    # S2 = #{g2<=PP-1, g3<=R3-1}
    S2 = P12[PPf - 1, R3f - 1]
    S3 = N - S1 - S2
    okp = (S1 > 0) & (S2 > 0) & (S3 > 0)
    S1, S2, S3, PPf, Qf = S1[okp], S2[okp], S3[okp], PPf[okp], Qf[okp]
    dmax = np.maximum(np.maximum(S1, S2), S3)
    dmin = np.minimum(np.minimum(S1, S2), S3)
    KIND.append(np.full(S1.size, 2, np.int64)); U.append(PPf); V.append(Qf)
    D.append(dmax - dmin); AREAS.append(np.stack([S1, S2, S3], 1))

    KIND = np.concatenate(KIND); U = np.concatenate(U); V = np.concatenate(V)
    D = np.concatenate(D); AREAS = np.concatenate(AREAS)
    order = np.lexsort((KIND, D))

    X = 3 * a + 1 + e; Y = 3 * b + 1 + e

    def masks(kind, u, v):
        if kind == 0:
            m1 = G1 >= u; m3 = G1 < v; m2 = ~m1 & ~m3
        elif kind == 1:
            m1 = G1 >= u; m2 = (~m1) & (G2 >= v); m3 = (~m1) & (G2 < v)
        else:
            r3 = u + v - n
            m1 = (G1 >= v) & (G3 >= r3)
            m2 = (G3 <= r3 - 1) & (G2 <= u - 1)
            m3 = ~(m1 | m2)
        return m1, m2, m3

    ncheck = [0]

    def valid(kind, u, v, areas):
        ms = masks(kind, u, v)
        sizes = [int(m.sum()) for m in ms]
        assert sorted(sizes) == sorted(int(x) for x in areas), (n, kind, u, v, sizes, areas)
        keys = [None] * 3
        for i in range(3):
            for j in range(i + 1, 3):
                if sizes[i] == sizes[j]:
                    ncheck[0] += 1
                    for k in (i, j):
                        if keys[k] is None:
                            keys[k] = canon(np.stack([X[ms[k]], Y[ms[k]]], 1))
                    if keys[i] == keys[j]:
                        return False
        return True

    first = None                      # global optimum
    cat = {0: None, 1: None, 2: None}  # per-category first valid
    for idx in order:
        k = int(KIND[idx]); u = int(U[idx]); v = int(V[idx]); d = int(D[idx])
        if first is not None and all(cat[c] is not None for c in cat):
            break
        if first is not None and cat[k] is not None:
            continue
        ar = [int(x) for x in AREAS[idx]]
        if valid(k, u, v, ar):
            rec = dict(defect=d, kind=int(k), u=u, v=v, areas=sorted(ar))
            if first is None:
                first = rec
            if cat[k] is None:
                cat[k] = rec

    out = dict(n=n, D3=first['defect'], best=first,
               best_parallel=cat[0], best_transversal=cat[1], best_Y=cat[2],
               unconstrained_min=int(D[order[0]]),
               n_congruence_checks=ncheck[0], time=round(time.time() - t0, 2))
    if per_l1:
        # min unconstrained defect per l1 (chord piece {g1>=l1}), both 2-chord fams
        best_by_l1 = np.full(twon, 10**9, np.int64)
        two = KIND < 2
        np.minimum.at(best_by_l1, U[two], D[two])
        out['min_defect_by_l1'] = best_by_l1[1:].tolist()  # index l1=1..2n-1
    return out


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 20
    nmin = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    results = {}
    bad = []
    for n in range(nmin, nmax + 1):
        r = solve(n, per_l1=True)
        results[n] = r
        mark = ''
        if n in PUBLISHED:
            mark = 'OK' if r['D3'] == PUBLISHED[n] else f"MISMATCH pub={PUBLISHED[n]}"
            if r['D3'] != PUBLISHED[n]:
                bad.append(n)
        print(f"n={n:3d}  D3={r['D3']:5d}  kind={r['best']['kind']}  areas={r['best']['areas']}"
              f"  unconstr={r['unconstrained_min']:5d}  checks={r['n_congruence_checks']:3d}"
              f"  t={r['time']:6.2f}s  {mark}", flush=True)
    HERE = os.path.dirname(os.path.abspath(__file__))
    # Merge into the stored data instead of overwriting it: the stored file holds
    # n = 2..300 and n = 306, 571 cited in the paper (Table 1).
    # A run with a small nmax must never truncate it.
    path = os.path.join(HERE, '..', 'data', 'd3_results.json')
    merged = {}
    if os.path.exists(path):
        with open(path) as f:
            merged = {int(k): v for k, v in json.load(f).items()}
    merged.update(results)
    with open(path, 'w') as f:
        json.dump({k: merged[k] for k in sorted(merged)}, f)
    print(f"MERGED {len(results)} new entries into {os.path.relpath(path)} ({len(merged)} total)")
    print("MISMATCHES:", bad if bad else "none")
    assert not bad, bad
