#!/usr/bin/env python3
"""Negative controls of check_perfect_logs.py: it must pass on a copy of the folder's logs and fail on each
corruption of that copy, one at a time.

    python3 tests/check_perfect_logs_controls.py [N]     # N: the n checked (default 38)

Everything happens in a temporary folder (mktemp); nothing in the project is written.
"""
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
N = int(sys.argv[1]) if len(sys.argv) > 1 else 38


def build(root):
    os.makedirs(os.path.join(root, 'logs', 'perfect'))
    os.makedirs(os.path.join(root, 'third'))
    shutil.copy(os.path.join(HERE, 'check_perfect_logs.py'), root)
    for n in range(3, 14):
        shutil.copy(os.path.join(HERE, 'logs', f'hex{n}_boxes.log'), os.path.join(root, 'logs'))
    shutil.copy(os.path.join(HERE, 'logs', 'hex13_walks.log'), os.path.join(root, 'logs'))
    for name in os.listdir(os.path.join(HERE, 'logs', 'perfect')):
        if name.endswith('.log'):
            shutil.copy(os.path.join(HERE, 'logs', 'perfect', name), os.path.join(root, 'logs', 'perfect'))
    for name in os.listdir(os.path.join(HERE, 'third')):
        if re.fullmatch(r'perfect_\d+\.txt', name):
            shutil.copy(os.path.join(HERE, 'third', name), os.path.join(root, 'third'))


def run(root):
    env = dict(os.environ, PYTHONDONTWRITEBYTECODE='1')
    r = subprocess.run([sys.executable, os.path.join(root, 'check_perfect_logs.py'), str(N)],
                       capture_output=True, text=True, env=env)
    return r.returncode


def edit(root, rel, fn):
    p = os.path.join(root, rel)
    s = open(p, encoding='utf-8').read()
    t = fn(s)
    assert t != s, ('the corruption changed nothing', rel)
    open(p, 'w', encoding='utf-8').write(t)


def first_window_line(s):
    return next(l for l in s.split('\n') if re.match(r'^\s+window \d+\.\.\d+:', l))


CONTROLS = [
    ('c01_box_window_deleted', 'logs/perfect/hex24_boxes_b0.log',
     lambda s: s.replace(first_window_line(s) + '\n', '', 1)),
    ('c02_third_placed_changed', 'third/perfect_28.txt',
     lambda s: re.sub(r'(window \d+\.\.\d+: )(\d+)', lambda m: m.group(1) + str(int(m.group(2)) + 6), s, count=1)),
    ('c03_box_cover_found', 'logs/perfect/hex20_boxes_b0.log',
     lambda s: s.replace('no cover', 'cover found', 1)),
    ('c04_third_no_exit', 'third/perfect_25.txt',
     lambda s: s.replace('exit 0', 'exit 1')),
    ('c05_third_nodes_far', 'third/perfect_22.txt',
     lambda s: re.sub(r'no cover, (\d+) nodes', lambda m: 'no cover, %d nodes' % (int(m.group(1)) + 5), s, count=1)),
    ('c06_box_classes_changed', 'logs/perfect/hex27_boxes_b0.log',
     lambda s: re.sub(r'(\d+) congruence classes', lambda m: '%d congruence classes' % (int(m.group(1)) + 1), s, count=1)),
    ('c07_box_summary_searched', 'logs/perfect/hex26_boxes_b0.log',
     lambda s: re.sub(r'(\d+) searched exhaustively', lambda m: '%d searched exhaustively' % (int(m.group(1)) + 1), s, count=1)),
    ('c08_box_not_complete', 'logs/perfect/hex21_boxes_b0.log',
     lambda s: s.replace('complete=1', 'complete=0', 1)),
    ('c09_walk_placed_changed', 'logs/perfect/hex19_walks_b0.log',
     lambda s: re.sub(r'(window \d+\.\.\d+: )(\d+)', lambda m: m.group(1) + str(int(m.group(2)) + 2), s, count=1)),
    ('c10_hex13_walk_window_deleted', 'logs/hex13_walks.log',
     lambda s: s.replace(next(l for l in s.split('\n') if re.match(r'^\s+window (\d+)\.\.\1:', l)) + '\n', '', 1)),
    ('c11_third_impossible_lost', 'third/perfect_29.txt',
     lambda s: s.replace('0 with a cover', '1 with a cover')),
    ('c12_box_window_of_width_one', 'logs/perfect/hex15_boxes_b0.log',
     lambda s: re.sub(r'window (\d+)\.\.(\d+):', lambda m: 'window %s..%d:' % (m.group(1), int(m.group(2)) + 1), s, count=1)),
    ('c13_third_window_moved', 'third/perfect_16.txt',
     lambda s: re.sub(r'window (\d+)\.\.(\d+):', lambda m: 'window %d..%d:' % (int(m.group(1)) + 1, int(m.group(2)) + 1), s, count=1)),
    ('c14_box_inventory_placed', 'logs/perfect/hex18_boxes_b0.log',
     lambda s: re.sub(r'(\d+) convex polyiamonds placed inside', lambda m: '%d convex polyiamonds placed inside' % (int(m.group(1)) - 1), s, count=1)),
]


def main():
    with tempfile.TemporaryDirectory() as tmp:
        root = os.path.join(tmp, 'base')
        build(root)
        assert run(root) == 0, 'check_perfect_logs.py fails on the untouched copy'
        print('passes on the untouched copy of the logs')
        for name, rel, fn in CONTROLS:
            work = os.path.join(tmp, name)
            build(work)
            edit(work, rel, fn)
            code = run(work)
            assert code != 0, (name, 'NOT detected')
            print('  detected ', name)
        work = os.path.join(tmp, 'c15_third_log_missing')
        build(work)
        os.remove(os.path.join(work, 'third', f'perfect_{N}.txt'))
        assert run(work) != 0, ('c15_third_log_missing', 'NOT detected')
        print('  detected  c15_third_log_missing')
    print('check_perfect_logs.py passes on the folder and fails on every corruption')


if __name__ == '__main__':
    main()
