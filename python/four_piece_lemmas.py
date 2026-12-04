"""Check of the three rigidity lemmas of the four-piece proof, from the definitions: cells counted one by
one, congruence by canonical forms under D6 and lattice translations. Usage: python3 four_piece_lemmas.py NMAX_APEX NMAX_YY (the paper: 16 10)"""
import itertools
import sys

import numpy as np

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')


def cells(n):
    out = [(a, b, s - a - b) for a in range(-n, n) for b in range(-n, n) for s in (-1, -2)
           if -n <= s - a - b <= n - 1]
    assert len(out) == 6 * n * n
    return np.array(out)


def verts(m):
    a, b, c = m
    if a + b + c == -1:
        return [(a + 1, b, c), (a, b + 1, c), (a, b, c + 1)]
    return [(a, b + 1, c + 1), (a + 1, b, c + 1), (a + 1, b + 1, c)]


MAPS = [(p, e) for p in itertools.permutations(range(3)) for e in (1, -1)]


def canon(cellset):
    best = None
    for p, e in MAPS:
        img = []
        for m in cellset:
            vs = [tuple(e * v[p[i]] for i in range(3)) for v in verts(m)]
            img.append(tuple(min(v[i] for v in vs) for i in range(3)))
        a = min(x[0] for x in img)
        b = min(x[1] for x in img)
        key = tuple(sorted((x[0] - a, x[1] - b, x[2] + a + b) for x in img))
        if best is None or key < best:
            best = key
    return best


def F(n, x, z):
    return 2 * (n - x) * (n + z) - (x * x if x < 0 else 0) - (z * z if z > 0 else 0)


def check_apex(n):
    C = cells(n)
    m1, m2, m3 = C[:, 0], C[:, 1], C[:, 2]
    bad = 0
    eq = 0
    for r1 in range(-n + 1, n):
        for r2 in range(-n + 1, n):
            r3 = -r1 - r2
            if abs(r3) > n - 1:
                continue
            for cls in 'AB':
                s = 1 if cls == 'A' else -1
                a1, a2, a3 = s * m1 + (0 if s == 1 else -1), s * m2 + (0 if s == 1 else -1), s * m3 + (0 if s == 1 else -1)
                # class B at y = inversion of class A at -y; a cell m maps to -m-1 under z -> -z
                y = (r1, r2, r3) if s == 1 else (-r1, -r2, -r3)
                W = [(a2 >= y[1]) & (a3 <= y[2] - 1), (a3 >= y[2]) & (a1 <= y[0] - 1), (a1 >= y[0]) & (a2 <= y[1] - 1)]
                tot = W[0].astype(int) + W[1].astype(int) + W[2].astype(int)
                assert (tot == 1).all(), (n, y, cls)
                f = [int(w.sum()) for w in W]
                assert f == [F(n, y[1], y[2]), F(n, y[2], y[0]), F(n, y[0], y[1])], (n, y, f)
                mirror = {(0, 2): y[1] == 0, (1, 2): y[0] == 0, (0, 1): y[2] == 0}
                for (i, j), on in mirror.items():
                    if (r1, r2) == (0, 0):
                        continue
                    if (f[i] == f[j]) != on:
                        bad += 1
                    if f[i] == f[j]:
                        eq += 1
                        Pi = [tuple(c) for c in C[W[i]]]
                        Pj = [tuple(c) for c in C[W[j]]]
                        if canon(Pi) != canon(Pj):
                            bad += 1
    return bad, eq


def check_yy(n):
    C = cells(n)
    m1, m3 = C[:, 0], C[:, 2]
    bad = eq = configs = 0
    for p in range(-n + 1, n):
        for q in range(-n + 1, n):
            if abs(p + q) > n - 1:
                continue
            for k in range(1, 2 * n):
                y2 = (p + k, q, -p - q - k)
                if max(abs(v) for v in y2) > n - 1:
                    continue
                configs += 1
                L = (m1 <= p - 1) & (m3 >= -p - q)
                R = (m1 >= p + k) & (m3 <= -p - q - k - 1)
                a, b = int(L.sum()), int(R.sum())
                if (a == b) != (k == -(2 * p + q)):
                    bad += 1
                if a == b:
                    eq += 1
                    if canon([tuple(c) for c in C[L]]) != canon([tuple(c) for c in C[R]]):
                        bad += 1
    return bad, eq, configs


def check_halfhex(n):
    C = cells(n)
    H = C[C[:, 1] >= 0]
    assert len(H) == 3 * n * n
    found = []
    for i in range(3):
        for c in range(-n + 1, n):
            if i == 1 and c <= 0:
                continue
            part = H[H[:, i] >= c]
            if 0 < len(part) < len(H) and 2 * len(part) == len(H):
                found.append((i, c, part))
    want = set()
    if n % 4 == 0:
        want = {(0, -n // 4), (2, -n // 4)}
    ok = {(i, c) for i, c, _ in found} == want
    classes = set()
    for i, c, part in found:
        rest = H[H[:, i] < c]
        classes.add(canon([tuple(x) for x in part]))
        classes.add(canon([tuple(x) for x in rest]))
    return ok, len(found), len(classes)


if __name__ == '__main__':
    NA, NY = int(sys.argv[1]), int(sys.argv[2])
    for n in range(2, NA + 1):
        bad, eq = check_apex(n)
        ok, nf, ncl = check_halfhex(n)
        line = f'n={n}: apex (both classes) mismatches={bad} equal pairs={eq}; half-hexagon ok={ok} bisecting chords={nf} classes={ncl}'
        if n <= NY:
            b2, e2, cf = check_yy(n)
            line += f'; YY configs={cf} mismatches={b2} equal outer pairs={e2}'
        print(line, flush=True)
        want = 2 if n % 4 == 0 else 0
        assert bad == 0 and eq == 12 * (n - 1), (n, bad, eq)
        assert ok and nf == want and ncl == want, (n, ok, nf, ncl)
        if n <= NY:
            assert b2 == 0, (n, b2)
