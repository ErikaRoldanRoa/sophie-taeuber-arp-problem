"""Independent classification of ALL convex 4-partitions of Hex(n) (all areas) by interface-network type.
Pieces = boxes {L_i<=m_i<=U_i-1} (every convex polyiamond is one). Exact cover by exactly 4 boxes.
Type: F = some lattice line z_i=c (|c|<n) is entirely interface; else by interior-vertex signature:
  each interior lattice vertex v with >=3 pieces: piece angle = 60 * (#of the 6 triangles at v in that piece).
  Y=(2,2,2), T=(3,2,1) [any order], X4=(3,1,1,1)/(2,2,1,1)/(2,1,2,1).
  YY: two Y's; TY: one Y + one T; PW: three T's + a piece with no boundary edge; else OTHER."""
import sys, time
from collections import Counter
if not __debug__:
    sys.exit('run without -O: the checks are assert statements')
n=int(sys.argv[1])
tris=[]
for m1 in range(-n,n):
    for m2 in range(-n,n):
        for ssum in (-1,-2):
            m3=ssum-m1-m2
            if -n<=m3<=n-1: tris.append((m1,m2,m3))
A=len(tris); assert A==6*n*n; idx={m:i for i,m in enumerate(tris)}
# vertices of triangle m: up (sum -1): (m1+1,m2,m3),(m1,m2+1,m3),(m1,m2,m3+1); down (sum -2): two coords raised
def verts(m):
    m1,m2,m3=m
    if m1+m2+m3==-1: return [(m1+1,m2,m3),(m1,m2+1,m3),(m1,m2,m3+1)]
    return [(m1,m2+1,m3+1),(m1+1,m2,m3+1),(m1+1,m2+1,m3)]
tri_verts=[verts(m) for m in tris]
vert_tris={}
for i,vs in enumerate(tri_verts):
    for v in vs: vert_tris.setdefault(v,[]).append(i)
edge_tris={}
for i,vs in enumerate(tri_verts):
    for a in range(3):
        for b in range(a+1,3):
            e=frozenset((vs[a],vs[b])); edge_tris.setdefault(e,[]).append(i)
interior_vertex=lambda v: max(abs(x) for x in v)<=n-1
# all boxes (dedup by triangle set) as bitmasks
boxes={}
rng=range(-n,n+1)
for L1 in rng:
  for U1 in range(L1+1,n+1):
    for L2 in rng:
      for U2 in range(L2+1,n+1):
        for L3 in rng:
          for U3 in range(L3+1,n+1):
            mask=0
            for i,(m1,m2,m3) in enumerate(tris):
                if L1<=m1<U1 and L2<=m2<U2 and L3<=m3<U3: mask|=1<<i
            if mask and mask not in boxes: boxes[mask]=(L1,U1,L2,U2,L3,U3)
pieces=list(boxes.keys()); print(f"n={n}: {len(pieces)} distinct convex pieces")
by_cell=[[] for _ in range(A)]
for pi,mask in enumerate(pieces):
    mm=mask
    while mm:
        b=mm&-mm; by_cell[b.bit_length()-1].append(pi); mm^=b
full=(1<<A)-1; parts=[]
def rec(cov,chosen,minpi):
    if cov==full:
        if len(chosen)==4: parts.append(list(chosen))
        return
    if len(chosen)==4: return
    free=~cov&full; cell=(free&-free).bit_length()-1
    for pi in by_cell[cell]:
        if pieces[pi]&cov: continue
        chosen.append(pi); rec(cov|pieces[pi],chosen,0); chosen.pop()
t0=time.time(); rec(0,[],0); print(f"convex 4-partitions: {len(parts)}  ({time.time()-t0:.1f}s)")
def piece_of(part):
    lab=[-1]*A
    for j,pi in enumerate(part):
        mm=pieces[pi]
        while mm:
            b=mm&-mm; lab[b.bit_length()-1]=j; mm^=b
    return lab
def classify(part):
    lab=piece_of(part)
    # full chord?
    for i in range(3):
        for c in range(-n+1,n):
            ok=True; found=False
            for e,ts in edge_tris.items():
                if len(ts)!=2: continue
                (v,w)=tuple(e)
                if v[i]==c and w[i]==c:
                    found=True
                    if lab[ts[0]]==lab[ts[1]]: ok=False; break
            if ok and found: return 'F'
    sig=[]
    for v,ts in vert_tris.items():
        if not interior_vertex(v) or len(ts)!=6: continue
        cnt=Counter(lab[t] for t in ts)
        if len(cnt)>=3: sig.append(tuple(sorted(cnt.values(),reverse=True)))
    sig.sort()
    enclosed=any(all(lab[ts[0]]==j and len(ts)==2 for e,ts in edge_tris.items() if lab[ts[0]]==j or (len(ts)==2 and lab[ts[1]]==j)) for j in range(4))
    # enclosed piece: no boundary edge (every edge of the piece is shared with another piece)
    enc=False
    for j in range(4):
        has_bdry=False
        for e,ts in edge_tris.items():
            if len(ts)==1 and lab[ts[0]]==j: has_bdry=True; break
        if not has_bdry: enc=True
    Y=(2,2,2); T=(3,2,1)
    if sig==[Y,Y]: return 'YY'
    if sig==[Y,T]: return 'TY'          # sig is sorted, and (2,2,2) < (3,2,1)
    if sig==[T,T,T] and enc: return 'PW'
    return 'OTHER:'+str(sig)+(' enc' if enc else '')
cnt=Counter(classify(p) for p in parts)
print("types:",dict(cnt))
assert set(cnt) <= {'F', 'YY', 'TY', 'PW'}, (n, cnt)
