#!/usr/bin/env python3
"""« No perfect partition of hex(n) », read back from the logs, for 13 <= n <= N (check_logs.py covers n <= 12).

    python3 check_perfect_logs.py [N]      # N: the largest n claimed (default: every n with both logs)

For every n from 13 to N it asserts, from the files of logs/ and third/:
  * two independent programs searched every pair (n, r) left by the area test, and each search ended with no
    cover: n = 13, the box and walk programs of the folder (logs/hex13_boxes.log, hex13_walks.log, their
    « defect <= 0 » lines); 14 <= n, the box program (logs/perfect/hexN_boxes_b0.log, or for the C version
    logs/perfect/hexN_perfect_boxes.log) and the third program (third/perfect_N.txt);
  * the two programs placed the same pieces (same number of placed convex polyiamonds and of classes) and
    searched the same windows, window by window, with the same numbers of placed pieces; every window line
    says « no cover », and the box program's says « complete=1 »; node counts agree up to one per window;
  * each program's summary says IMPOSSIBLE (or « 0 with a cover ») for the number of windows listed, and its
    log ends with « exit 0 »;
  * for 14 <= n <= 23 the walk program (logs/perfect/hexN_walks_b0.log) agrees as a third program.
It prints the number of pairs for 3 <= n <= N (the windows searched at defect 0, counted from the box program's
logs, logs/hexN_boxes.log for n <= 13). It proves nothing by itself: it checks that the logs say what the paper
says. Its own test is tests/check_perfect_logs_controls.py (one corruption at a time; each must make it fail).
"""
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LOGS = os.path.join(HERE, 'logs')
REV = os.path.join(HERE, 'third')

if not __debug__:
    raise SystemExit('run without -O: the checks of this program are assert statements')

HEAD = re.compile(r'^hex\((\d+)\)(?: \[[^\]]*\])?: (\d+) cells; (\d+) convex polyiamonds placed inside'
                  r'(?: \(the hexagon left out\))?, (\d+) congruence classes')
WIN = re.compile(r'^\s+window (\d+)\.\.(\d+): (\d+) placed pieces, (.*)$')
WIN_OK = re.compile(r'^no cover, (\d+) nodes(?:, complete=1)? \([\d.]+s\)$')
SUM_OURS = re.compile(r'^\s+defect <= 0: IMPOSSIBLE \((\d+) windows excluded by the area sum, (\d+) searched exhaustively')
SUM_REV = re.compile(r'^hex\((\d+)\), defect <= 0: (\d+) windows ruled out by the area check, (\d+) searched '
                     r'.*, 0 with a cover,')


def read(path):
    assert os.path.exists(path), ('missing log', path)
    return open(path, encoding='utf-8').read().split('\n')


def parse(path, n, ours, need_complete):
    """(placed, classes, {window: (placed, nodes)}, excluded, searched) from one defect-0 log."""
    lines = read(path)
    heads = [HEAD.match(l) for l in lines]
    heads = [m for m in heads if m and int(m.group(1)) == n]
    assert len(heads) == 1, (path, 'inventory line', len(heads))
    placed, classes = int(heads[0].group(3)), int(heads[0].group(4))
    wins = {}
    for l in lines:
        m = WIN.match(l)
        if not m:
            continue
        lo, hi = int(m.group(1)), int(m.group(2))
        assert lo == hi, (path, 'a window of width > 0 in a defect-0 log', l)
        ok = WIN_OK.match(m.group(4))
        assert ok, (path, 'window without « no cover »', l)
        if need_complete:
            assert 'complete=1' in m.group(4), (path, 'window not complete', l)
        assert lo not in wins, (path, 'window listed twice', lo)
        wins[lo] = (int(m.group(3)), int(ok.group(1)))
    if ours:
        sums = [SUM_OURS.match(l) for l in lines]
        sums = [s for s in sums if s]
        assert len(sums) == 1, (path, 'summary line', len(sums))
        excluded, searched = int(sums[0].group(1)), int(sums[0].group(2))
    else:
        sums = [SUM_REV.match(l) for l in lines]
        sums = [s for s in sums if s and int(s.group(1)) == n]
        assert len(sums) == 1, (path, 'summary line', len(sums))
        excluded, searched = int(sums[0].group(2)), int(sums[0].group(3))
    assert searched == len(wins), (path, 'summary says', searched, 'windows; listed', len(wins))
    assert excluded + searched == 6 * n * n - 1, (path, 'windows do not add up to 6n^2 - 1', excluded, searched)
    assert [l for l in lines if l.strip()][-1] == 'exit 0', (path, 'does not end with « exit 0 »')
    return placed, classes, wins, excluded, searched


def section13(path):
    """The defect-0 part of an exact-value log of hex(13): its summary and its windows of width 0. A defect-0
    section is complete when it ends with its IMPOSSIBLE line, whatever the run did later: hex13_walks.log was
    stopped during defect 2 (« exit 143 »), after its defect-0 and defect-1 sections had ended."""
    lines = read(path)
    sums = [SUM_OURS.match(l) for l in lines]
    sums = [s for s in sums if s]
    assert len(sums) == 1, (path, 'defect-0 summary', len(sums))
    wins = {}
    for l in lines:
        m = WIN.match(l)
        if m and m.group(1) == m.group(2):
            assert WIN_OK.match(m.group(4)), (path, 'window without « no cover »', l)
            wins[int(m.group(1))] = int(m.group(3))
    assert len(wins) == int(sums[0].group(2)), (path, len(wins), sums[0].group(2))
    assert int(sums[0].group(1)) + int(sums[0].group(2)) == 6 * 13 * 13 - 1, (path, 'windows do not add up')
    return int(sums[0].group(1)), int(sums[0].group(2)), wins


def first_program(n):
    # the C version first: for n = 30 the Python driver's log stopped one window at its time limit (UNDECIDED)
    for name in (f'hex{n}_perfect_boxes.log', f'hex{n}_boxes_b0.log'):
        p = os.path.join(LOGS, 'perfect', name)
        if os.path.exists(p):
            return p
    raise AssertionError(('no log of the box program', n))


def largest_n():
    n = 13
    while True:
        try:
            first_program(n + 1)
        except AssertionError:
            return n
        if not os.path.exists(os.path.join(REV, f'perfect_{n + 1}.txt')):
            return n
        n += 1


def main():
    top = int(sys.argv[1]) if len(sys.argv) > 1 else largest_n()
    assert top >= 13, 'n starts at 13 here (check_logs.py covers n <= 12)'
    pairs = 0
    for n in range(3, 14):
        sums = [SUM_OURS.match(l) for l in read(os.path.join(LOGS, f'hex{n}_boxes.log'))]
        sums = [s for s in sums if s]
        assert len(sums) == 1, (n, 'defect-0 summary of the box program', len(sums))
        pairs += int(sums[0].group(2))
    e1, s1, w1 = section13(os.path.join(LOGS, 'hex13_boxes.log'))
    e2, s2, w2 = section13(os.path.join(LOGS, 'hex13_walks.log'))
    assert (e1, s1) == (e2, s2) and w1 == w2, (13, 'box and walk programs differ at defect 0')
    print(' 13  box and walk programs: same %d windows of %d, no cover' % (s1, 6 * 13 * 13 - 1))
    for n in range(14, top + 1):
        a = parse(first_program(n), n, True, True)
        b = parse(os.path.join(REV, f'perfect_{n}.txt'), n, False, False)
        assert a[:2] == b[:2], (n, 'inventories differ', a[:2], b[:2])
        assert a[3:] == b[3:], (n, 'window counts differ', a[3:], b[3:])
        assert sorted(a[2]) == sorted(b[2]), (n, 'windows differ', sorted(a[2]), sorted(b[2]))
        for w in a[2]:
            assert a[2][w][0] == b[2][w][0], (n, w, 'placed pieces differ', a[2][w][0], b[2][w][0])
            assert abs(a[2][w][1] - b[2][w][1]) <= 1, (n, w, 'node counts differ by more than one')
        third = ''
        if n <= 23:
            c = parse(os.path.join(LOGS, 'perfect', f'hex{n}_walks_b0.log'), n, True, True)
            assert c[:2] == a[:2] and c[3:] == a[3:] and \
                {w: v[0] for w, v in c[2].items()} == {w: v[0] for w, v in a[2].items()}, (n, 'walk program differs')
            third = ', walk program too'
        pairs += a[4]
        big = max(v[1] for v in a[2].values())
        print(f'{n:3d}  {a[4]:2d} windows of {6 * n * n - 1}, same in both programs{third}; '
              f'largest search {big} nodes')
    print(f'no perfect partition for 13 <= n <= {top}, by two programs each; with check_logs.py (n <= 12): '
          f'every n <= {top}. Pairs (n, r) left by the area test for 3 <= n <= {top}: {pairs}')


if __name__ == '__main__':
    main()
