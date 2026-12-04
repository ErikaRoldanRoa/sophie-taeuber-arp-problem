#!/usr/bin/env python3
"""Tables 2 and 3 of the paper (see README.md, "What this repository computes"), read back from the logs and the witnesses.

    python3 check_logs.py            # a few seconds (it re-runs the two witness checkers)

For every n = 1..12 it asserts, from the files of logs/ and witnesses/:
  * the two programs printed the same inventory (classes that fit, pieces placed inside);
  * each of them reports every defect smaller than S(n) IMPOSSIBLE, with the same numbers of
    windows excluded by the area sum and searched exhaustively;
  * for n >= 6, window by window: every window of those defects has its own line "no cover,
    complete=1", there are as many such lines as the summary says, the two programs searched
    the same windows with the same numbers of placed pieces, and each log comes from the
    program it is named after (the first line names the geometry and the engine);
  * for n <= 5: the first program lists as many searched windows as it counts, and the second
    program (logs/paper_walks_1-5.log) gives the same two numbers for every defect >= 1;
  * a partition of hex(n) with defect S(n) is stored in witnesses/ (the file is read here: its
    n, at least one partition, the areas) and both checkers accept it
    (small_hex_boxes.py --check-cube and check_witness_walks.py, run here).
It proves nothing by itself: it checks that the logs say what Tables 2 and 3 of the paper and README.md say. Its own test is
tests/check_logs_controls.py (one corruption at a time; each must make it fail). Re-running
the searches is `verify_paper_claims.sh` and the commands of the README.
"""
import json
import os
import re
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
LOGS = os.path.join(HERE, 'logs')
S = {1: 2, 2: 4, 3: 3, 4: 4, 5: 3, 6: 4, 7: 4, 8: 4, 9: 5, 10: 4, 11: 3, 12: 2}
WITNESS = {1: 'hex1_all_optimal.json', 2: 'hex2_all_optimal.json', 3: 'hex3_all_optimal.json',
           4: 'hex4_all_optimal.json', 5: 'hex5_all_optimal.json', 6: 'hex6_all_optimal.json',
           7: 'hex7_all_optimal.json', 8: 'hex8_defect4_walks.json',
           9: 'hex9_defect5_boxes-dlx.json', 10: 'hex10_defect4_boxes-dlx.json',
           11: 'hex11_defect3_boxes.json', 12: 'hex12_defect2_boxes.json'}
# the logs of the driver hexdefect.py, per n and program (several files are read one after
# the other)
DRIVER = {('boxes', n): [f'hex{n}_boxes.log'] for n in range(6, 13)}
DRIVER.update({('walks', n): [f'hex{n}_walks.log'] for n in range(6, 13)})
DRIVER[('walks', 9)] = ['hex9_walks.log', 'hex9_walks_b4.log']
TAG = {'boxes': '[boxes + lowcell]', 'walks': '[walks + dlx]'}

WINDOW = re.compile(r'^\s+window (\d+)\.\.(\d+): (\d+) placed pieces, (.*)$')
GOOD = re.compile(r'^no cover, \d+ nodes, complete=1 \([\d.]+s\)(?: \[\d+ parts\])?$')
IMPOSSIBLE = re.compile(r'^\s+defect <= (\d+): IMPOSSIBLE \((\d+) windows excluded by the area '
                        r'sum, (\d+) searched exhaustively')
HEAD = re.compile(r'^hex\((\d+)\) (\[[^\]]*\])')

if not __debug__:
    raise SystemExit('run without -O: the checks of this program are assert statements')


def read(name):
    return open(os.path.join(LOGS, name), encoding='utf-8').read()


def section(text, n):
    """The part of a log about hex(n): from its 'hex(n)' header line to the next header."""
    m = re.search(rf'^hex\({n}\)[ :\[]', text, re.M)
    assert m, n
    nxt = re.search(r'^hex\(\d+\)[ :\[]', text[m.end():], re.M)
    return text[m.start():m.end() + nxt.start()] if nxt else text[m.start():]


def impossible(text):
    """{defect: (windows excluded, windows searched)} for the lines 'defect <= B: IMPOSSIBLE'."""
    out = {}
    for line in text.splitlines():
        m = IMPOSSIBLE.match(line)
        if m:
            assert int(m.group(1)) not in out, ('defect reported twice', line)
            out[int(m.group(1))] = (int(m.group(2)), int(m.group(3)))
    return out


def inventory(text):
    m = re.search(r'(\d+) convex polyiamonds placed inside, (?:in )?(\d+) congruence classes', text)
    if m:
        return int(m.group(2)), int(m.group(1))
    m = re.search(r'(\d+) congruence classes fit; (\d+) convex polyiamonds placed inside', text)
    return int(m.group(1)), int(m.group(2))


def driver(kind, n):
    """A log of hexdefect.py, window by window: ({defect: (excluded, searched)},
    {defect: {smallest area: placed pieces}}, inventory)."""
    imp, wins, inv = {}, {}, None
    for name in DRIVER[(kind, n)]:
        text = read(name)
        heads = [HEAD.match(l) for l in text.splitlines() if HEAD.match(l)]
        assert len(heads) == 1 and int(heads[0].group(1)) == n, (name, 'one run of hex(n) per log')
        assert heads[0].group(2) == TAG[kind], (name, heads[0].group(2), 'is not', TAG[kind])
        if inv is None:
            inv = inventory(text)
        assert inventory(text) == inv, name
        current = {}
        for line in text.splitlines():
            w = WINDOW.match(line)
            if w:
                lo, hi = int(w.group(1)), int(w.group(2))
                assert (hi - lo, lo) not in current, ('window twice', name, line)
                current[(hi - lo, lo)] = (int(w.group(3)), w.group(4), line)
                continue
            m = IMPOSSIBLE.match(line)
            if m:
                b = int(m.group(1))
                assert b not in imp, ('defect reported twice', name, line)
                assert all(k[0] == b for k in current), (name, b, 'a window of another width')
                for (_, lo), (placed, rest, raw) in current.items():
                    assert GOOD.match(rest), (name, 'not a complete search without cover', raw)
                assert len(current) == int(m.group(3)), \
                    (name, b, f'{len(current)} window lines, the summary says {m.group(3)}')
                imp[b] = (int(m.group(2)), int(m.group(3)))
                wins[b] = {lo: placed for (_, lo), (placed, _, _) in current.items()}
                current = {}
            elif re.match(r'^\s+defect <= \d+:', line):
                current = {}                      # ACHIEVED, UNDECIDED: not a lower bound
    return imp, wins, inv


def boxes(n):
    """First program: ({defect: (excluded, searched)}, windows or None, inventory)."""
    if n <= 5:
        t = section(read('small_hex_boxes_1-5_all.log'), n)
        imp = impossible(t)
        listed = re.findall(r'defect <= (\d+): IMPOSSIBLE[^\n]*\n\s+windows searched, by smallest '
                            r'area: \[([^\]]*)\]', t)
        for b, areas in listed:
            k = len(areas.split(',')) if areas.strip() else 0
            assert k == imp[int(b)][1], (n, b, 'windows listed and counted')
        assert len(listed) == len(imp), (n, 'a list of windows for every defect')
        return imp, None, inventory(t)
    imp, wins, inv = driver('boxes', n)
    if n == 6:                                   # also the program of n <= 5, on its own
        t = section(read('small_hex_boxes_6.log'), n)
        assert impossible(t) == imp and inventory(t) == inv, 'small_hex_boxes_6.log'
    return imp, wins, inv


def walks(n):
    """Second program: the same three things."""
    if n <= 5:
        t = section(read('all_optimal_walks_5.log'), n)
        m = re.search(r'minimum defect (\d+):', t)
        assert int(m.group(1)) == S[n]              # its loop stops at the first defect with a cover
        # the program run on its own: the same two numbers for every defect >= 1
        p = section(read('paper_walks_1-5.log'), n)
        imp = {int(b): (int(a), int(c)) for b, a, c in re.findall(
            r'cart <= (\d+): IMPOSSIBLE \((\d+) windows ruled out by area-sum, (\d+) by exhaustive '
            r'exact cover\)', p)}
        m = re.search(r'cart <= (\d+): ACHIEVABLE', p)
        assert m and int(m.group(1)) == S[n], (n, 'paper_walks_1-5.log')
        assert sorted(imp) == list(range(1, S[n])), (n, sorted(imp))
        return imp, None, inventory(t)
    return driver('walks', n)


def witness(n):
    """The stored partition: read here, then given to the two checkers."""
    name = WITNESS[n]
    path = os.path.join(HERE, 'witnesses', name)
    data = json.load(open(path))
    assert data['n'] == n, (name, 'is a partition of hex(%s)' % data['n'])
    parts = data['partitions'] if 'partitions' in data else [data['pieces']]
    assert len(parts) >= 1, (name, 'holds no partition')
    for part in parts:
        areas = sorted(len(piece) for piece in part)
        assert len(part) >= 2 and sum(areas) == 6 * n * n, (name, areas)
        assert areas[-1] - areas[0] == S[n], (name, areas)
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    a = subprocess.run([sys.executable, os.path.join(HERE, 'small_hex_boxes.py'), '--check-cube', path],
                       capture_output=True, text=True, env=env)
    b = subprocess.run([sys.executable, os.path.join(HERE, 'check_witness_walks.py'), path],
                       capture_output=True, text=True, env=env)
    assert a.returncode == 0 and b.returncode == 0, (name, a.stderr[-300:], b.stderr[-300:])
    line = a.stdout.splitlines()[0]
    m = re.search(r'hex\((\d+)\).*defect (\d+)', line)
    assert m and int(m.group(1)) == n and int(m.group(2)) == S[n], (name, line)
    return len(parts)


print('  n  S(n)  classes  placed pieces   windows searched / all, at defect S(n) - 1')
for n in range(1, 13):
    ib, wb, (cb, pb) = boxes(n)
    iw, ww, (cw, pw) = walks(n)
    assert (cb, pb) == (cw, pw), (n, cb, pb, cw, pw)
    assert sorted(b for b in ib if b < S[n]) == list(range(S[n])), (n, sorted(ib))
    assert S[n] not in ib and S[n] not in iw, (n, 'defect S(n) reported impossible')
    for b in range(S[n]):
        assert sum(ib[b]) == 6 * n * n - 1, (n, b, ib[b])
        if b in iw or n >= 6:
            assert iw[b] == ib[b], (n, b, iw.get(b), ib[b])
        else:
            assert b == 0 and n <= 5              # the second small program starts at defect 1
        if wb is not None:
            assert wb[b] == ww[b], (n, b, 'the two programs did not search the same windows, or '
                                    'not with the same numbers of placed pieces')
    k = witness(n)
    how = 'same windows, window by window' if wb is not None else \
        'same counts of windows; second program also run on its own'
    print(f'{n:3d}  {S[n]:3d}  {cb:7d}  {pb:13d}   {ib[S[n] - 1][1]:3d} / {6 * n * n - 1:<4d}  {how}',
          flush=True)
print('every value of the table is backed by the two programs and a witness accepted by both '
      'checkers')
