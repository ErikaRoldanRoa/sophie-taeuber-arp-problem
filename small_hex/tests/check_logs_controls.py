#!/usr/bin/env python3
"""Negative controls for check_logs.py: the test of the checker.

    python3 tests/check_logs_controls.py        # about a minute

For each control: a fresh copy of what check_logs.py reads (the three scripts, independent/,
logs/, witnesses/) in a temporary directory, ONE corruption, then `python3 check_logs.py`
there. Every control must make it fail (DETECTED); the first one, with no corruption, must
pass. Exit 0 only then."""
import json, os, re, shutil, subprocess, sys, tempfile
SRC = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WORK = tempfile.mkdtemp(prefix='check_logs_controls_')
KEEP = ['check_logs.py', 'small_hex_boxes.py', 'check_witness_walks.py', 'independent', 'logs', 'witnesses']

def fresh(name):
    d = os.path.join(WORK, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    for k in KEEP:
        s = os.path.join(SRC, k)
        (shutil.copytree if os.path.isdir(s) else shutil.copy2)(s, os.path.join(d, k))
    return d

def run(d):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    r = subprocess.run([sys.executable, os.path.join(d, 'check_logs.py')], capture_output=True, text=True, env=env)
    last = (r.stderr.strip().splitlines() or r.stdout.strip().splitlines() or [''])[-1]
    return r.returncode, last[:150]

def sub(d, rel, pattern, repl, count=1, must=True):
    p = os.path.join(d, rel)
    t = open(p, encoding='utf-8').read()
    new, k = re.subn(pattern, repl, t, count=count, flags=re.M)
    assert k >= 1 or not must, ('pattern not found', rel, pattern)
    open(p, 'w', encoding='utf-8').write(new)

results = []
def control(name, what, fn):
    d = fresh(name)
    fn(d)
    rc, last = run(d)
    results.append((name, what, rc, last))
    print(f'{"DETECTED    " if rc else "NOT DETECTED"} [{name}] {what}\n      exit {rc}: {last}', flush=True)

# 0. baseline
control('c00_baseline', 'no corruption (must pass)', lambda d: None)

# 1. window counts in the summary line
control('c01_count_walks', 'hex8_walks.log: "31 searched" -> "30 searched" at defect 3',
        lambda d: sub(d, 'logs/hex8_walks.log', r'(defect <= 3: IMPOSSIBLE \(352 windows excluded by the area sum, )31', r'\g<1>30'))
control('c02_count_boxes', 'hex8_boxes.log: "352 windows excluded" -> "351" at defect 3',
        lambda d: sub(d, 'logs/hex8_boxes.log', r'defect <= 3: IMPOSSIBLE \(352', 'defect <= 3: IMPOSSIBLE (351'))
control('c03_count_small', 'small_hex_boxes_1-5_all.log, hex(4): "18 searched" -> "17 searched" at defect 3',
        lambda d: sub(d, 'logs/small_hex_boxes_1-5_all.log', r'(defect <= 3: IMPOSSIBLE \(77 windows excluded by the area sum, )18', r'\g<1>17'))
def both_counts(d):
    for f in ('logs/hex8_boxes.log', 'logs/hex8_walks.log'):
        sub(d, f, r'defect <= 3: IMPOSSIBLE \(352 windows excluded by the area sum, 31', 'defect <= 3: IMPOSSIBLE (353 windows excluded by the area sum, 30')
control('c04_count_both_consistent', '(two edits) hex8 boxes AND walks: 352/31 -> 353/30 at defect 3 (window lines untouched)', both_counts)

# 2. per-window lines
control('c05_window_line_deleted', 'hex8_boxes.log: one "window ..: no cover" line of defect 3 deleted',
        lambda d: sub(d, 'logs/hex8_boxes.log', r'^    window 33\.\.36: .*\n', ''))
control('c06_window_complete0', 'hex8_walks.log: one window line of defect 3 "complete=1" -> "complete=0"',
        lambda d: sub(d, 'logs/hex8_walks.log', r'^(    window 33\.\.36: .*)complete=1', r'\g<1>complete=0'))
control('c07_window_coverfound', 'hex12_boxes.log: a window of defect 1 "no cover" -> "COVER FOUND"',
        lambda d: sub(d, 'logs/hex12_boxes.log', r'^(    window 95\.\.96: \d+ placed pieces, )no cover', r'\g<1>COVER FOUND'))
control('c08_window_undecided', 'hex10_walks.log: a window line of defect 3 replaced by "UNDECIDED (stopped after 60s)"',
        lambda d: sub(d, 'logs/hex10_walks.log', r'^(    window 45\.\.48: \d+ placed pieces, ).*$', r'\g<1>UNDECIDED (stopped after 60s)'))
control('c09_hex9_window_deleted', 'hex9_boxes.log: one of the 44 window lines of defect 4 deleted',
        lambda d: sub(d, 'logs/hex9_boxes.log', r'^    window 33\.\.37: .*\n', ''))
control('c10_hex9_window_complete0', 'hex9_boxes.log: the window 28..32 of defect 4 "complete=1" -> "complete=0"',
        lambda d: sub(d, 'logs/hex9_boxes.log', r'^(    window 28\.\.32: .*)complete=1', r'\g<1>complete=0'))
control('c11_hex9_missing_impossible', 'hex9_boxes.log: the line "defect <= 4: IMPOSSIBLE ..." deleted',
        lambda d: sub(d, 'logs/hex9_boxes.log', r'^  defect <= 4: IMPOSSIBLE.*\n', ''))

# 3. a missing IMPOSSIBLE line
control('c12_missing_impossible_boxes', 'hex7_boxes.log: the line "defect <= 2: IMPOSSIBLE ..." deleted',
        lambda d: sub(d, 'logs/hex7_boxes.log', r'^  defect <= 2: IMPOSSIBLE.*\n', ''))
control('c13_missing_impossible_walks', 'hex12_walks.log: the line "defect <= 1: IMPOSSIBLE ..." deleted',
        lambda d: sub(d, 'logs/hex12_walks.log', r'^  defect <= 1: IMPOSSIBLE.*\n', ''))
control('c14_impossible_to_undecided', 'hex10_walks.log: "defect <= 3: IMPOSSIBLE" -> "defect <= 3: UNDECIDED"',
        lambda d: sub(d, 'logs/hex10_walks.log', r'defect <= 3: IMPOSSIBLE', 'defect <= 3: UNDECIDED'))
control('c15_walks_small_min_defect', 'all_optimal_walks_5.log, hex(4): "minimum defect 4" -> "minimum defect 3"',
        lambda d: sub(d, 'logs/all_optimal_walks_5.log', r'(hex\(4\).*\n  minimum defect )4', r'\g<1>3'))
control('c16_extra_impossible', 'hex7_boxes.log: an extra line "defect <= 4: IMPOSSIBLE (267 ..., 26 ...)" appended',
        lambda d: open(os.path.join(d, 'logs/hex7_boxes.log'), 'a').write('  defect <= 4: IMPOSSIBLE (267 windows excluded by the area sum, 26 searched exhaustively, 1 nodes, 1.0s)\n'))

# 4. inventory
control('c17_inventory_walks', 'hex7_walks.log: "143721 convex polyiamonds placed inside" -> 143722',
        lambda d: sub(d, 'logs/hex7_walks.log', r'143721 convex', '143722 convex'))
control('c18_inventory_classes_small', 'all_optimal_walks_5.log, hex(3): "64 congruence classes fit" -> 65',
        lambda d: sub(d, 'logs/all_optimal_walks_5.log', r'64 congruence classes fit', '65 congruence classes fit'))
control('c19_second_log_is_first', 'hex12_walks.log replaced by a copy of hex12_boxes.log (one program, two file names)',
        lambda d: shutil.copy2(os.path.join(d, 'logs/hex12_boxes.log'), os.path.join(d, 'logs/hex12_walks.log')))

# 5. witnesses
def wit(d, name):
    return os.path.join(d, 'witnesses', name)
def missing_cell(d):
    p = wit(d, 'hex12_defect2_boxes.json'); data = json.load(open(p))
    data['pieces'][0] = data['pieces'][0][:-1]
    json.dump(data, open(p, 'w'))
control('c20_witness_missing_cell', 'hex12_defect2_boxes.json: one cell removed from the first piece', missing_cell)
def moved_cell(d):
    p = wit(d, 'hex10_defect4_boxes-dlx.json'); data = json.load(open(p))
    c = data['pieces'][0].pop()             # the union stays hex(10); two pieces change
    data['pieces'][1].append(c)
    json.dump(data, open(p, 'w'))
control('c21_witness_cell_moved', 'hex10_defect4_boxes-dlx.json: one cell moved from piece 0 to piece 1 (still a cover)', moved_cell)
def dup_cell(d):
    p = wit(d, 'hex9_defect5_boxes-dlx.json'); data = json.load(open(p))
    data['pieces'][0][-1] = list(data['pieces'][1][0])      # a cell twice, another one missing
    json.dump(data, open(p, 'w'))
control('c22_witness_overlap', 'hex9_defect5_boxes-dlx.json: one cell of piece 0 replaced by a cell of piece 1', dup_cell)
def congruent_hex1(d):
    # hex(1): three unit triangles (pairwise congruent) and one trapezoid of area 3: defect 2 = S(1)
    cells = [(a, b, s - a - b) for b in (-1, 0) for a in (-1, 0) for s in (-1, -2) if -1 <= s - a - b <= 0]
    assert len(cells) == 6
    # walk around the centre: order the six cells by angle of their centroid
    import math
    def ang(m):
        up = sum(m) == -1
        cz = [(3 * m[i] + (1 if up else 2)) / 3 for i in range(3)]
        x = cz[0] - cz[2] * 0.5 - cz[1] * 0.5; y = (cz[1] - cz[2]) * math.sqrt(3) / 2
        return math.atan2(y, x)
    ring = sorted(cells, key=ang)
    part = [[list(ring[0])], [list(ring[1])], [list(ring[2])], [list(c) for c in ring[3:]]]
    json.dump({'n': 1, 'defect': 2, 'partitions': [part]}, open(wit(d, 'hex1_all_optimal.json'), 'w'))
control('c23_witness_congruent', 'hex1_all_optimal.json: hex(1) = three unit triangles + one trapezoid (defect 2, congruent pieces)', congruent_hex1)
control('c24_witness_empty', 'hex5_all_optimal.json replaced by {"n": 5, "defect": 3, "partitions": []} (no partition at all)',
        lambda d: json.dump({'n': 5, 'defect': 3, 'partitions': []}, open(wit(d, 'hex5_all_optimal.json'), 'w')))
control('c25_witness_wrong_n', 'hex8_defect4_walks.json replaced by a copy of hex6_defect4_boxes.json (a partition of hex(6), defect 4)',
        lambda d: shutil.copy2(wit(d, 'hex6_defect4_boxes.json'), wit(d, 'hex8_defect4_walks.json')))
control('c26_witness_wrong_n_all', 'hex3_all_optimal.json replaced by a copy of hex5_all_optimal.json (hex(5), defect 3)',
        lambda d: shutil.copy2(wit(d, 'hex5_all_optimal.json'), wit(d, 'hex3_all_optimal.json')))
def worse_witness(d):
    shutil.copy2(wit(d, 'hex8_defect8_boxes_minarea65.json'), wit(d, 'hex8_defect4_walks.json'))
control('c27_witness_worse_defect', 'hex8_defect4_walks.json replaced by the defect-8 five-piece partition of hex(8)', worse_witness)
def nonconvex(d):
    # hex(1) into two pieces: an L-shaped (non-convex) set of 3 cells cannot exist in 6 cells around a point;
    # use hex(2): merge two pieces of a valid partition that do not form a convex set
    p = wit(d, 'hex2_all_optimal.json'); data = json.load(open(p))
    done = False
    for part in data['partitions']:
        if len(part) == 6 and not done:
            part.sort(key=len)
            a = part.pop(0); b = part.pop(0)       # areas 2 and 3 -> one piece of area 5: areas 4,4,5,5,6 defect 2
            part.append(a + b)
            done = True
            data['partitions'] = [part]
    data['defect'] = max(len(q) for q in data['partitions'][0]) - min(len(q) for q in data['partitions'][0])
    json.dump(data, open(p, 'w'))
control('c28_witness_merged', 'hex2_all_optimal.json: one partition, its pieces of area 2 and 3 merged into one piece', nonconvex)

missed = [r for r in results[1:] if not r[2]]
print('\nSUMMARY: %d controls, %d detected, %d not detected' % (len(results) - 1, len(results) - 1 - len(missed), len(missed)))
for name, what, rc, last in results:
    print(f'  {"detected" if rc else "PASSES  "}  {name}')
shutil.rmtree(WORK, ignore_errors=True)
if results[0][2] != 0:
    raise SystemExit('the baseline, with no corruption, does not pass')
if missed:
    raise SystemExit('%d corruption(s) not detected' % len(missed))
print('check_logs.py passes on the folder and fails on every corruption')
