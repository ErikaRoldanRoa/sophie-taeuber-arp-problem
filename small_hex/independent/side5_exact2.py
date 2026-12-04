#!/usr/bin/env python3
"""Exact minimum defect of hex(5).

Determines the true minimum defect (écart) over all partitions of hex(5) into >= 2
pairwise non-congruent convex polyiamonds, using the independent HiGHS/MILP exact-cover
engine (all 12 orientations of every piece; geometry from indep_verify.py).

Method: for k = 1, 2, 3 in increasing order, test whether some écart-k partition exists
(area-window necessary condition first, then MILP). The first achievable k is the exact
minimum, and the check at k-1 proves nothing smaller exists.
"""
import os, sys, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from scipy.sparse import lil_matrix
from scipy.optimize import milp, LinearConstraint, Bounds
import indep_verify as iv

N = 5
BOARD_AREA = 6 * N * N          # 150


def area_sum_feasible(target, win, caps):
    """Can `target` be written as a sum of DISTINCT areas from `win`,
    each area n used at most caps[i] times, with >= 2 pieces total?"""
    def rec(i, rem, pieces):
        if i == len(win):
            return rem == 0 and pieces >= 2
        n = win[i]
        for x in range(caps[i] + 1):
            if x * n > rem:
                break
            if rec(i + 1, rem - x * n, pieces + x):
                return True
        return False
    return rec(0, target, 0)


def milp_exact_cover(placements, board, min_pieces=2):
    """Return chosen placements (list of (shape, cov)) of an exact cover, or None if infeasible."""
    board_cells = sorted(board)
    cell_idx = {c: i for i, c in enumerate(board_cells)}
    shape_set = sorted({p[0] for p in placements})
    shape_idx = {s: i for i, s in enumerate(shape_set)}
    n = len(placements)
    m = len(board_cells)
    ns = len(shape_set)
    rows = m + ns + 1
    A = lil_matrix((rows, n))
    lb = np.full(rows, -np.inf)
    ub = np.full(rows, np.inf)
    for r in range(m):
        lb[r] = ub[r] = 1.0
    for j in range(ns):
        ub[m + j] = 1.0
    r = m + ns
    lb[r] = float(min_pieces)
    for p_idx, (shape, cov) in enumerate(placements):
        for c in cov:
            A[cell_idx[c], p_idx] = 1
        A[m + shape_idx[shape], p_idx] = 1
        A[m + ns, p_idx] = 1
    res = milp(
        c=np.zeros(n),
        integrality=np.ones(n),
        bounds=Bounds(np.zeros(n), np.ones(n)),
        constraints=LinearConstraint(A.tocsr(), lb, ub),
        options={"disp": False},
    )
    if res.status == 2:
        return None
    if res.status != 0:
        raise RuntimeError(f"milp status {res.status}: {res.message}")
    xs = np.round(res.x).astype(int)
    return [placements[i] for i in range(n) if xs[i]]


def verify_witness(sol, board, all_shapes):
    """Return True and a message if `sol` is a valid partition (exact cover, convex, distinct)."""
    covs = [p[1] for p in sol]
    union = set().union(*covs)
    disjoint = sum(len(c) for c in covs) == len(union)
    covers = union == set(board)
    shapes = [iv.canon_cells(c) for c in covs]
    convex = all(s in all_shapes for s in shapes)
    distinct = len(set(shapes)) == len(shapes)
    areas = sorted(len(c) for c in covs)
    ok = disjoint and covers and convex and distinct and len(sol) >= 2
    return ok, dict(disjoint=disjoint, covers=covers, convex=convex, distinct=distinct,
                    areas=areas, defect=max(areas) - min(areas))


def main():
    t0 = time.time()
    print(f"hex({N}): board area {BOARD_AREA}; enumerating convex polyiamonds area 1..{BOARD_AREA-1} ...", flush=True)
    shapes = iv.enumerate_convex(BOARD_AREA - 1)
    board = iv.hex_cells(N)

    usable_by_area = {}
    for area in sorted(shapes):
        if area >= BOARD_AREA:
            continue
        usable_by_area[area] = [c for c in shapes[area] if iv.fits(c, board)]
    total_usable = sum(len(v) for v in usable_by_area.values())
    print(f"usable pieces fitting hex({N}): {total_usable}", flush=True)
    fit_count = {a: len(v) for a, v in usable_by_area.items()}
    all_shapes = set()
    for area in shapes:
        all_shapes.update(shapes[area])
    print(f"enumeration ready in {time.time()-t0:.1f}s", flush=True)

    achievable_k = None
    for k in (1, 2, 3):
        found = None
        n_area_skip = 0
        n_milp = 0
        for m in range(1, BOARD_AREA):
            win = list(range(m, m + k + 1))
            caps = [fit_count.get(x, 0) for x in win]
            if not area_sum_feasible(BOARD_AREA, win, caps):
                n_area_skip += 1
                continue
            ws = []
            for x in win:
                ws.extend(usable_by_area.get(x, []))
            ps = iv.placements_of(ws, board)
            sol = milp_exact_cover(ps, board, min_pieces=2)
            n_milp += 1
            if sol is not None:
                found = (m, sol)
                print(f"  écart <= {k}: FOUND (window m={m}, {len(ps)} placements)", flush=True)
                break
            print(f"  écart <= {k}: window {m}..{m+k} infeasible ({len(ws)} shapes, {len(ps)} placements)", flush=True)
        if found is None:
            print(f"==> écart <= {k} is IMPOSSIBLE ({n_area_skip} windows ruled out by area-sum, {n_milp} by MILP)", flush=True)
        else:
            m, sol = found
            ok, info = verify_witness(sol, board, all_shapes)
            print(f"==> écart <= {k} is ACHIEVABLE; witness: {info}", flush=True)
            assert ok, "witness failed verification"
            achievable_k = k
            break

    print()
    if achievable_k is not None:
        print(f"CONCLUSION: the exact minimum defect of hex(5) is {achievable_k}.", flush=True)
    else:
        print("could not determine (unexpected).", flush=True)

    # Save the optimal witness explicitly (re-run the found window)
    if achievable_k is not None:
        for m in range(1, BOARD_AREA):
            win = list(range(m, m + achievable_k + 1))
            caps = [fit_count.get(x, 0) for x in win]
            if not area_sum_feasible(BOARD_AREA, win, caps):
                continue
            ws = []
            for x in win:
                ws.extend(usable_by_area.get(x, []))
            ps = iv.placements_of(ws, board)
            sol = milp_exact_cover(ps, board, min_pieces=2)
            if sol is not None:
                ok, info = verify_witness(sol, board, all_shapes)
                assert ok
                areas = info["areas"]
                assert info["defect"] == achievable_k
                witness = [sorted(p[1]) for p in sol]
                out_path = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                        f"sets_hex5_{achievable_k}.json")
                json.dump([[areas, witness]], open(out_path, "w"))
                print(f"optimal witness (areas {areas}, defect {info['defect']}) written to {out_path}", flush=True)
                break

    print(f"\nTOTAL TIME {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
