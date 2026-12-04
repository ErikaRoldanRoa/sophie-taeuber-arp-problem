#!/usr/bin/env python3
"""Final verification suite for the D_3(n) structure conjecture.
    python3 d3_conjecture_test.py [more_results.json ...]
reads ../data/d3_results.json (written by d3_fast.py: every n <= 300 and n = 306, 571) and, if given,
further result files of d3_fast.py; two files must agree where they overlap."""
import json, math, os, sys

if not __debug__:
    sys.exit('run without -O: the checks are assert statements')

HERE = os.path.dirname(os.path.abspath(__file__))
RES = json.load(open(os.path.join(HERE, '..', 'data', 'd3_results.json')))
RES = {int(k): v for k, v in RES.items()}
for _path in sys.argv[1:]:
    for _k, _v in json.load(open(_path)).items():
        assert int(_k) not in RES or RES[int(_k)]['D3'] == _v['D3'], ('result files disagree at n =', _k)
        RES[int(_k)] = _v
NS = sorted(RES)


def spread(t): return max(t) - min(t)


def II_x(n, x):
    """II(x) of Conjecture 6.3: the smallest spread of the deviations from 2n^2 over all T-partitions
    whose chord piece has x - n strips (area x^2 - n^2, deviation e = x^2 - 3n^2), congruence ignored.
    In the coordinates of the proof of Theorem 2 the chord is z2 = alpha = 2n - x and the second cut is
    z1 = w, with -(n-1) <= w <= x - n - 1 (it meets the chord inside hex(n)).
      w >= 0 (c = n + w): the deviations are e, d = 2cs - 3n^2 (s = 3n - x) and -e - d.
      w < 0: the piece P1 has deviation delta = alpha(2n - alpha) + |w|(2n - |w|) + 2|w| alpha, the
             identity (**) of that proof, so the deviations are e, delta and -e - delta."""
    e = x*x - 3*n*n; s = 3*n - x; alpha = 2*n - x
    best = 10**9
    for c in range(n, x):                      # w = c - n >= 0
        d = 2*c*s - 3*n*n
        A2 = 2*n*n + d  # middle/corner piece area must be positive, and third too
        A3 = 2*n*n - e - d
        if A2 <= 0 or A3 <= 0: continue
        best = min(best, spread((e, d, -e - d)))
    for aw in range(1, n):                     # w = -aw < 0
        delta = alpha*(2*n - alpha) + aw*(2*n - aw) + 2*aw*alpha
        if 2*n*n + delta <= 0 or 2*n*n - e - delta <= 0: continue
        best = min(best, spread((e, delta, -e - delta)))
    return best


def I_pair(n, x, k):
    if x == k: return 10**9
    if (x - n) + (k - n) > 2*n - 1: return 10**9
    mid = 6*n*n - x*x - k*k
    if mid + 2*n*n <= 0: return 10**9
    return spread((x*x - 3*n*n, k*k - 3*n*n, mid))


def compressed(n):
    xf = int(math.isqrt(3*n*n))          # floor(n sqrt3)
    xc = xf + 1
    cands = [12*n - 5]
    for x in (xf, xc):
        if n < x < 2*n:
            cands.append(II_x(n, x))
    if n < xf and xc < 2*n:
        cands.append(I_pair(n, xf, xc))
    return min(cands)


def delta3(n):
    return min(abs(x*x - 3*n*n) for x in range(n + 1, 2*n))


print("=== check 1: Y_min(n) == 12n-5 for all n>=3 in table ===")
bad = [n for n in NS if n >= 3 and RES[n].get('best_Y') and RES[n]['best_Y']['defect'] != 12*n - 5]
have = [n for n in NS if RES[n].get('best_Y')]
print("checked:", len(have), "violations:", bad if bad else "NONE")
assert not bad, bad

print("\n=== check 2: compressed conjecture D3 = min(II(xf), II(xc), I(xf,xc), 12n-5) ===")
bad = []
for n in NS:
    p = compressed(n)
    if p != RES[n]['D3']:
        bad.append((n, RES[n]['D3'], p))
print("checked n:", NS)
print("violations:", bad if bad else "NONE: exact for all computed n")
assert not bad, bad

print("\n=== check 3: lower bound D3 >= min(ceil(3*delta3/2), 12n-5), and D3>=3 ===")
bad = [n for n in NS if RES[n]['D3'] < min((3*delta3(n) + 1)//2, 12*n - 5)]
bad3 = [n for n in NS if RES[n]['D3'] < 3]
print("violations:", bad if bad else "NONE", "| D3<3 anywhere:", bad3 if bad3 else "NO")
assert not bad and not bad3, (bad, bad3)

print("\n=== check 4: infinite-family predictions vs table ===")
fams = {
 'e=-2, D3=3 subfamily {11,153,2131,...}': [(11, 3), (153, 3)],
 'e=-2, odd members D3=2s': [(3, 8), (41, 104), (571, 1448)],
 'e=+1 family D3=s=3n-x': [(4, 5), (15, 19), (56, 71), (209, 265)],
 'e=-8 family D3=12': [(6, 12), (22, 12), (82, 12), (306, 12)],
 'e=+6 alt members D3=9': [(5, 9), (71, 9)],
}
for name, pairs in fams.items():
    res = all(RES[n]['D3'] == v for n, v in pairs if n in RES)
    print(f"  {name}: {'OK' if res else 'FAIL'} {[(n, RES[n]['D3']) for n, v in pairs if n in RES]}")
    assert res, name

print("\n=== check 5: growth stats ===")
main = [n for n in NS if n <= 100]
nmax, ratio = max(((n, RES[n]['D3']/n) for n in main), key=lambda t: t[1])
print("max D3/n on 2..100: n=%d ratio=%.3f" % (nmax, ratio))
if set(range(2, 101)) <= set(NS):
    assert nmax == 95, nmax
nall, rall = max(((n, RES[n]['D3'] / n) for n in NS if n >= 2), key=lambda t: t[1])
print("max D3/n on all computed n: n=%d, D3=%d, ratio %d/%d = %.3f" % (nall, RES[nall]['D3'], RES[nall]['D3'], nall, rall))
if set(range(2, 301)) <= set(NS):
    assert nall == 129, nall
if 571 in RES:
    print("2*(3-sqrt3) =", 2*(3-math.sqrt(3)), " 2s/n at n=571:", RES[571]['D3']/571)
else:
    print("2*(3-sqrt3) =", 2*(3-math.sqrt(3)), " (n=571 not in RES; skipping 2s/n)")
small = sorted((n, RES[n]['D3']) for n in NS if RES[n]['D3'] <= 33)
print("all n with D3 <= 33:", small)

print("\n=== check 6: D3(n) <= 2 floor(n sqrt3) + 1 (the statements after Observation 5.6) ===")
viol = [n for n in NS if n >= 2 and RES[n]['D3'] > 2 * math.isqrt(3 * n * n) + 1]
eq = [n for n in NS if n >= 2 and RES[n]['D3'] == 2 * math.isqrt(3 * n * n) + 1]
print("violations:", viol if viol else "NONE", "| equality at:", eq)
assert not viol, viol
if set(range(2, 301)) <= set(NS):
    assert [n for n in eq if n <= 300] == [24, 95, 129, 177, 248, 282], eq
obs = [n for n in NS if n <= 100 or n in (153, 209, 306, 571)]
print("equality among the n of Observation 5.6:", [n for n in eq if n in obs])
