#!/usr/bin/env python3
"""c(k), the number of congruence classes of convex polyiamonds of area k, for every k <= K, by the
side tuples of Section 2 (exact integers). Every convex polyiamond is given by a quadruple (s, t, a, d)
with s, t >= 1, 0 <= a, d <= min(s, t), not a = d = s = t; its side tuple is
(a, s - a, t - d, d, s - d, t - a) and its area 2st - a^2 - d^2; its class is the minimum of the tuple
over the 6 cyclic shifts of the tuple and of its reversal. The area is at least max(s, t), and for
s <= t the area 2st - a^2 - d^2 >= 2s(t - s) bounds t, so the scan is complete.
Compares c(k) with the b-file of OEIS A096004 (https://oeis.org/A096004/b096004.txt) and lists the k with
c(k) = 1.
    ck_bfile_check.py K bfile"""
import sys
from math import isqrt

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

K = int(sys.argv[1])
orb = {}
pairs = 0
for s in range(1, K + 1):
    for t in range(1, K + 1):
        m = min(s, t)
        # need 2st - 2m^2 <= K (area at most K is possible)
        if 2 * s * t - 2 * m * m > K:
            if t > s:
                break
            continue
        pairs += 1
        for a in range(0, m + 1):
            # d in [0, m] with 1 <= 2st - a^2 - d^2 <= K
            lo2 = 2 * s * t - a * a - K       # d^2 >= lo2
            hi2 = 2 * s * t - a * a - 1       # d^2 <= hi2
            if hi2 < 0:
                continue
            dlo = 0 if lo2 <= 0 else isqrt(lo2 - 1) + 1
            dhi = min(m, isqrt(hi2))
            for d in range(dlo, dhi + 1):
                if a == d == s == t:
                    continue
                k = 2 * s * t - a * a - d * d
                assert 1 <= k <= K
                tup = (a, s - a, t - d, d, s - d, t - a)
                assert min(tup) >= 0
                best = None
                for base in (tup, tup[::-1]):
                    for r in range(6):
                        c = base[r:] + base[:r]
                        if best is None or c < best:
                            best = c
                orb.setdefault(k, set()).add(best)
c = {k: len(orb.get(k, ())) for k in range(1, K + 1)}
bfile = {}
for line in open(sys.argv[2]):
    line = line.strip()
    if not line or line.startswith('#'):
        continue
    i, v = line.split()
    bfile[int(i)] = int(v)
diff = [k for k in range(1, K + 1) if c[k] != bfile[k]]
ones = [k for k in range(1, K + 1) if c[k] == 1]
print('pairs (s,t) scanned:', pairs)
print('k with c(k) != b-file:', diff)
assert not diff, diff
print('k with c(k) == 1:', ones)
assert ones == [k for k in (1, 2, 3, 5) if k <= K], ones
print('c(1..20) =', [c[k] for k in range(1, 21)])
