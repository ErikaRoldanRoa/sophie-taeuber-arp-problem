/* perfect_boxes.c -- has hex(N) a perfect partition?  Self-contained, integers only.
 *
 *   perfect_boxes N [SECONDS]            (SECONDS: time limit per window; 0 or absent: none)
 *   perfect_boxes N SECONDS LO HI        control mode, one window (see CONTROL below)
 *
 * A perfect partition of hex(N) is a partition into r >= 2 pairwise non-congruent convex
 * polyiamonds of one area k, with r k = 6 N^2. For every divisor k of 6 N^2 the program
 *   (1) counts the congruence classes of convex polyiamonds of area k that fit in hex(N);
 *       with fewer than r classes there is no such partition (the window is "excluded");
 *   (2) otherwise places every such piece in hex(N) and searches exhaustively for an exact
 *       cover of the hexagon by placed pieces, at most one per class.
 * It answers IMPOSSIBLE only when every search ended with complete=1 and no cover.
 *
 * This is the box program of hexdefect.py (its geometry, its area formula, its class key)
 * and the search of highcell.c, written again in one C file so that no instance file is
 * needed: the instances of hex(30) take gigabytes as text. It shares no code with the
 * walk program nor with the third program (third/perfect_search.c).
 *
 * GEOMETRY (cube coordinates). A point is z = (z1, z2, z3) with z1 + z2 + z3 = 0; a unit
 * triangle is an integer triple m with m1 + m2 + m3 in {-1, -2}, it occupies
 * {m_i <= z_i <= m_i + 1}; hex(N) has the cells with -N <= m_i <= N - 1. A convex polyiamond
 * is a box {l_i <= z_i <= h_i} whose six bounds are attained (tight); its cells are the
 * triples with l_i <= m_i <= h_i - 1. For given (l1, h1, l2, h2) the tight boxes inside
 * hex(N) are those with
 *      max(-N, -h1-h2) <= l3 <= min(-h1-l2, -h2-l1),   max(-l1-h2, -l2-h1, l3+1) <= h3 <= min(N, -l1-l2).
 * AREA. With T = -(l1+l2+l3) and widths w_i = h_i - l_i:  area = T^2 - sum_i max(0, T - w_i)^2.
 * For every kept piece the cells are also counted one by one and must give the same number.
 * CONGRUENCE. The 12 isometries of the lattice fixing the origin are the signed permutations
 * of the coordinates; with the translations they are all its isometries. A permutation
 * permutes the widths and keeps T; the sign change keeps the widths and sends T to
 * w1 + w2 + w3 - T. So the class of a piece is (sorted widths, min(T, w1 + w2 + w3 - T)).
 * SEARCH. The highest uncovered cell must be the highest cell of the piece that covers it:
 * at each step only the placed pieces whose highest cell is that cell are tried
 * (iterative depth-first search on bit masks).
 * CONTROL. With LO HI the program takes every piece with LO <= area <= HI (no divisor
 * condition) and searches one exact cover of hex(N) by pairwise non-congruent pieces. A cover
 * is printed piece by piece ("PIECE l1 l2 l3 h1 h2 h3 area") so that another program can
 * check it. This is the only way to see the search find something: in the first mode every
 * answer so far is "no cover".
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef unsigned long long u64;
typedef struct { signed char l[3], h[3]; int area; int cls; } Piece;
typedef struct { u64 key; int area; } Cls;

static int N, NC, NW;
static int *cellid;                         /* [type][m1+N][m2+N] -> index, or -1 */
static Piece *P; static long NP, PCAP;
static u64 *pkey;

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static int imax(int a, int b) { return a > b ? a : b; }
static int imin(int a, int b) { return a < b ? a : b; }
#define CID(s, a, b) cellid[((s) * (2 * N) + ((a) + N)) * (2 * N) + ((b) + N)]

static void build_cells(void) {
    cellid = malloc(sizeof(int) * 2 * (2 * N) * (2 * N));
    NC = 0;
    for (int b = -N; b < N; b++)                     /* rows of constant m2, then m1, then the two types */
        for (int a = -N; a < N; a++)
            for (int s = 0; s < 2; s++) {
                int c = -(s + 1) - a - b;            /* m3 */
                CID(s, a, b) = (c >= -N && c <= N - 1) ? NC++ : -1;
            }
    if (NC != 6 * N * N) { fprintf(stderr, "cell count %d\n", NC); exit(1); }
    NW = (NC + 63) / 64;
}

/* cells of the box as a mask (if m), their number, and the highest cell */
static int box_cells(const Piece *p, u64 *m, int *top) {
    int cnt = 0, hi = -1;
    if (m) memset(m, 0, sizeof(u64) * NW);
    for (int b = p->l[1]; b < p->h[1]; b++)
        for (int a = p->l[0]; a < p->h[0]; a++)
            for (int s = 0; s < 2; s++) {
                int c = -(s + 1) - a - b;
                if (c < p->l[2] || c > p->h[2] - 1) continue;
                int id = CID(s, a, b);
                if (id < 0) { fprintf(stderr, "cell outside the hexagon\n"); exit(1); }
                cnt++; if (id > hi) hi = id;
                if (m) m[id >> 6] |= 1ULL << (id & 63);
            }
    if (top) *top = hi;
    return cnt;
}

static int cmp_u64(const void *a, const void *b) { u64 x = *(const u64 *)a, y = *(const u64 *)b; return x < y ? -1 : x > y; }

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: perfect_boxes N [SECONDS]\n"); return 2; }
    N = atoi(argv[1]);
    double limit = argc > 2 ? atof(argv[2]) : 0;
    int control = argc > 4, WLO = control ? atoi(argv[3]) : 0, WHI = control ? atoi(argv[4]) : 0;
    if (N < 1 || N > 84) { fprintf(stderr, "N out of range (1..84)\n"); return 2; }
    if (control && (WLO < 1 || WHI < WLO)) { fprintf(stderr, "bad LO HI\n"); return 2; }
    double t0 = now();
    build_cells();
    int total = NC;

    /* every tight box whose area divides 6 N^2 (the hexagon itself left out) */
    for (int l1 = -N; l1 < N; l1++) for (int h1 = l1 + 1; h1 <= N; h1++)
    for (int l2 = -N; l2 < N; l2++) for (int h2 = l2 + 1; h2 <= N; h2++) {
        int a3 = imax(-N, -h1 - h2), b3 = imin(-h1 - l2, -h2 - l1);
        int a4 = imax(-l1 - h2, -l2 - h1), b4 = imin(N, -l1 - l2);
        for (int l3 = a3; l3 <= b3; l3++) {
            int T = -(l1 + l2 + l3);
            for (int h3 = imax(a4, l3 + 1); h3 <= b4; h3++) {
                int w[3] = { h1 - l1, h2 - l2, h3 - l3 };
                int area = T * T;
                for (int i = 0; i < 3; i++) if (T > w[i]) area -= (T - w[i]) * (T - w[i]);
                if (area <= 0 || area >= total) continue;
                if (control ? (area < WLO || area > WHI) : (total % area != 0)) continue;
                if (NP == PCAP) { PCAP = PCAP ? 2 * PCAP : 1 << 16; P = realloc(P, PCAP * sizeof(Piece)); pkey = realloc(pkey, PCAP * sizeof(u64)); if (!P || !pkey) { perror("realloc"); return 1; } }
                Piece *p = &P[NP];
                p->l[0] = l1; p->l[1] = l2; p->l[2] = l3; p->h[0] = h1; p->h[1] = h2; p->h[2] = h3; p->area = area; p->cls = -1;
                /* class: sorted widths and min(T, sum w - T) */
                int a = w[0], b = w[1], c = w[2], t;
                if (a > b) { t = a; a = b; b = t; } if (b > c) { t = b; b = c; c = t; } if (a > b) { t = a; a = b; b = t; }
                int Tm = imin(T, w[0] + w[1] + w[2] - T);
                if (Tm < 0 || c > 0xffff || Tm > 0xffff) { fprintf(stderr, "key out of range\n"); return 1; }
                pkey[NP] = ((u64)a << 48) | ((u64)b << 32) | ((u64)c << 16) | (u64)Tm;
                NP++;
            }
        }
    }
    /* classes */
    u64 *ks = malloc(sizeof(u64) * (NP + 1)); memcpy(ks, pkey, sizeof(u64) * NP);
    qsort(ks, NP, sizeof(u64), cmp_u64);
    long ncls = 0; for (long i = 0; i < NP; i++) if (i == 0 || ks[i] != ks[i - 1]) ks[ncls++] = ks[i];
    int *cls_area = malloc(sizeof(int) * (ncls + 1)); for (long i = 0; i < ncls; i++) cls_area[i] = -1;
    int *classes_of_area = calloc(total + 1, sizeof(int));
    long *pieces_of_area = calloc(total + 1, sizeof(long));
    for (long i = 0; i < NP; i++) {
        u64 *q = bsearch(&pkey[i], ks, ncls, sizeof(u64), cmp_u64);
        int c = (int)(q - ks); P[i].cls = c;
        if (cls_area[c] < 0) { cls_area[c] = P[i].area; classes_of_area[P[i].area]++; }
        else if (cls_area[c] != P[i].area) { fprintf(stderr, "a class with two areas\n"); return 1; }
        pieces_of_area[P[i].area]++;
    }
    if (control) printf("hex(%d) [perfect_boxes, control]: %d cells; %ld convex polyiamonds placed inside, %ld congruence classes "
           "(only the pieces of area %d to %d) (%.1fs)\n", N, total, NP, ncls, WLO, WHI, now() - t0);
    else printf("hex(%d) [perfect_boxes]: %d cells; %ld convex polyiamonds placed inside, %ld congruence classes "
           "(only the pieces whose area divides the area of the hexagon) (%.1fs)\n", N, total, NP, ncls, now() - t0);
    fflush(stdout);

    int nused_words = (int)((ncls + 63) / 64);
    u64 *used = calloc(nused_words + 1, sizeof(u64));
    int excluded = 0, searched = 0, undecided = 0, covers = 0;
    u64 allnodes = 0;
    for (int A = control ? WLO : 1; A < (control ? WLO + 1 : total); A++) {
        int AH = control ? WHI : A;                      /* the window is A..AH */
        int r = total / A;                               /* a cover has at most r pieces */
        if (!control && (total % A || classes_of_area[A] < r)) { excluded++; continue; }     /* r >= 2 since A < total */
        double tw = now();
        long nr = 0;
        for (int a = A; a <= AH && a < total; a++) nr += pieces_of_area[a];
        u64 *mask = calloc((size_t)(nr + 1) * NW, sizeof(u64));
        int *rcls = malloc(sizeof(int) * (nr + 1)), *topc = malloc(sizeof(int) * (nr + 1));
        long *rpiece = malloc(sizeof(long) * (nr + 1));
        if (!mask || !rcls || !topc || !rpiece) { perror("malloc"); return 1; }
        long k = 0;
        for (long i = 0; i < NP; i++) if (P[i].area >= A && P[i].area <= AH) {
            int cnt = box_cells(&P[i], mask + (size_t)k * NW, &topc[k]);
            if (cnt != P[i].area) { fprintf(stderr, "area formula %d, cells counted %d\n", P[i].area, cnt); return 1; }
            rcls[k] = P[i].cls; rpiece[k] = i; k++;
        }
        if (k != nr) { fprintf(stderr, "piece count\n"); return 1; }
        /* rows grouped by their highest cell */
        int *first_of = calloc(NC + 2, sizeof(int)); int *rows_by_top = malloc(sizeof(int) * (nr + 1));
        for (long i = 0; i < nr; i++) first_of[topc[i] + 1]++;
        for (int c = 1; c <= NC; c++) first_of[c] += first_of[c - 1];
        int *fill = calloc(NC + 1, sizeof(int));
        for (long i = 0; i < nr; i++) rows_by_top[first_of[topc[i]] + fill[topc[i]]++] = (int)i;
        /* iterative depth-first search; a cover has exactly r pieces */
        int D = r + 2;
        u64 *cov = calloc((size_t)D * NW, sizeof(u64));
        int *top = malloc(sizeof(int) * D), *cursor = malloc(sizeof(int) * D), *pick = malloc(sizeof(int) * D);
        memset(used, 0, sizeof(u64) * (nused_words + 1));
        u64 nodes = 1; int d = 0, found = 0, timed = 0;
        #define HIGHEST(cv, out) do { out = -1; for (int w_ = NW - 1; w_ >= 0; w_--) { \
            u64 all_ = (w_ == NW - 1 && (NC & 63)) ? ((1ULL << (NC & 63)) - 1) : ~0ULL; u64 f_ = ~(cv)[w_] & all_; \
            if (f_) { out = w_ * 64 + 63 - __builtin_clzll(f_); break; } } } while (0)
        HIGHEST(cov, top[0]); cursor[0] = first_of[top[0]];
        while (d >= 0) {
            if (top[d] < 0) { found = 1; break; }                       /* everything is covered */
            int advanced = 0;
            if (d < r) while (cursor[d] < first_of[top[d] + 1]) {
                int row = rows_by_top[cursor[d]++];
                int c = rcls[row];
                if (used[c >> 6] >> (c & 63) & 1) continue;
                const u64 *m = mask + (size_t)row * NW; const u64 *cv = cov + (size_t)d * NW;
                int clash = 0;
                for (int w = 0; w < NW; w++) if (m[w] & cv[w]) { clash = 1; break; }
                if (clash) continue;
                used[c >> 6] |= 1ULL << (c & 63);
                pick[d] = row;
                u64 *nx = cov + (size_t)(d + 1) * NW;
                for (int w = 0; w < NW; w++) nx[w] = cv[w] | m[w];
                d++;
                HIGHEST(nx, top[d]); cursor[d] = top[d] >= 0 ? first_of[top[d]] : 0;
                nodes++; advanced = 1;
                break;
            }
            if (!advanced) {
                d--;
                if (d >= 0) { int c = rcls[pick[d]]; used[c >> 6] &= ~(1ULL << (c & 63)); }
            }
            if (limit > 0 && (nodes & 0xfffff) == 0 && now() - tw > limit) { timed = 1; break; }
        }
        allnodes += nodes;
        if (timed) { undecided++; printf("    window %d..%d: %ld placed pieces, UNDECIDED (stopped after %.0fs), %llu nodes\n", A, AH, nr, limit, nodes); }
        else {
            searched++; covers += found;
            printf("    window %d..%d: %ld placed pieces, %s, %llu nodes, complete=%d (%.1fs)\n", A, AH, nr,
                   found ? "COVER FOUND" : "no cover", nodes, found ? 0 : 1, now() - tw);
            if (found) for (int i = 0; i < d; i++) {
                const Piece *q = &P[rpiece[pick[i]]];
                printf("PIECE %d %d %d %d %d %d %d\n", q->l[0], q->l[1], q->l[2], q->h[0], q->h[1], q->h[2], q->area);
            }
        }
        fflush(stdout);
        free(mask); free(rcls); free(topc); free(rpiece); free(first_of); free(rows_by_top); free(fill); free(cov); free(top); free(cursor); free(pick);
    }
    if (control) { printf("  control window %d..%d: %s\n", WLO, WHI, covers ? "a cover exists" : undecided ? "UNDECIDED" : "no cover"); return 0; }
    if (covers) printf("  defect <= 0: ACHIEVED in %d window(s)\n", covers);
    else if (undecided) printf("  defect <= 0: UNDECIDED (%d windows stopped by the time limit; %d searched exhaustively, %llu nodes, %.1fs)\n", undecided, searched, allnodes, now() - t0);
    else printf("  defect <= 0: IMPOSSIBLE (%d windows excluded by the area sum, %d searched exhaustively, %llu nodes, %.1fs)\n", excluded, searched, allnodes, now() - t0);
    return 0;
}
