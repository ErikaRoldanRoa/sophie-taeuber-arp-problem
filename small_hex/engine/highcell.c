/* highcell.c -- exact cover of a board by pieces, at most one piece per class.
 *
 *   highcell INSTANCE [first|count] [LIMIT [PART NPARTS]]
 *
 * Same instance format and same output lines as lowcell.c and dlx.c, with which it shares no
 * code: INSTANCE is  NCELLS NCLASSES NROWS,  then one line per row:  CLASS K c1 ... cK.
 *
 * Method: the search sweeps from the other end. The HIGHEST uncovered cell must be the highest
 * cell of the piece that covers it, so at each step only the rows whose highest cell is that
 * cell are tried. The search is iterative (an explicit stack of levels, no recursion).
 *
 * Output:  "SOL r1 r2 ..." per solution printed, then
 *          "RESULT solutions=<count> nodes=<count> complete=<0|1>".
 * Mode first stops at the first solution; mode count enumerates all of them.
 * PART NPARTS: the valid choices of the second piece are numbered in the order met, and this
 * process explores those whose number is PART modulo NPARTS (the order is the same in every
 * process, so NPARTS processes together explore every branch exactly once).
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef unsigned long long u64;
#define WORDS 16                     /* up to 1024 cells    */
#define CLASSWORDS 256               /* up to 16384 classes */
#define MAXDEPTH 1100

static int ncells, nclasses, nrows, nw;
static u64 *mask;                    /* row masks, nw words each */
static int *cls;
static int *first_of, *rows_by_top;  /* rows grouped by their highest cell */

static u64 cov[MAXDEPTH][WORDS];     /* cells covered when entering level d */
static int top[MAXDEPTH];            /* highest uncovered cell at level d   */
static int cursor[MAXDEPTH];         /* next position to try in its bucket  */
static int pick[MAXDEPTH];           /* row chosen at level d               */
static u64 used[CLASSWORDS];

static int highest_free(const u64 *c) {
    for (int w = nw - 1; w >= 0; w--) {
        u64 all = (w == nw - 1 && (ncells & 63)) ? ((1ULL << (ncells & 63)) - 1) : ~0ULL;
        u64 freebits = ~c[w] & all;
        if (freebits) return w * 64 + 63 - __builtin_clzll(freebits);
    }
    return -1;
}

int main(int argc, char **argv) {
    int first_only = 1;
    u64 limit = 0, part = 0, nparts = 1, dealt = 0, nodes = 0, solutions = 0;
    if (argc < 2) { fprintf(stderr, "usage: highcell INSTANCE [first|count] [LIMIT [PART NPARTS]]\n"); return 2; }
    if (argc > 2 && strcmp(argv[2], "count") == 0) first_only = 0;
    if (argc > 3) limit = strtoull(argv[3], NULL, 10);
    if (argc > 5) {
        part = strtoull(argv[4], NULL, 10); nparts = strtoull(argv[5], NULL, 10);
        if (nparts < 1 || part >= nparts) { fprintf(stderr, "bad PART NPARTS\n"); return 2; }
    }
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 2; }
    if (fscanf(f, "%d %d %d", &ncells, &nclasses, &nrows) != 3) return 2;
    nw = (ncells + 63) / 64;
    if (nw > WORDS || (nclasses + 63) / 64 > CLASSWORDS || ncells >= MAXDEPTH) {
        fprintf(stderr, "instance too large\n"); return 2;
    }
    mask = calloc((size_t)(nrows + 1) * nw, sizeof(u64));
    cls = malloc(sizeof(int) * (nrows + 1));
    int *topcell = malloc(sizeof(int) * (nrows + 1));
    for (int r = 0; r < nrows; r++) {
        int k;
        if (fscanf(f, "%d %d", &cls[r], &k) != 2 || cls[r] < 0 || cls[r] >= nclasses || k < 1) return 2;
        topcell[r] = -1;
        for (int i = 0; i < k; i++) {
            int c;
            if (fscanf(f, "%d", &c) != 1 || c < 0 || c >= ncells) return 2;
            u64 *m = mask + (size_t)r * nw;
            if (m[c / 64] & (1ULL << (c % 64))) return 2;          /* repeated cell */
            m[c / 64] |= 1ULL << (c % 64);
            if (c > topcell[r]) topcell[r] = c;
        }
    }
    fclose(f);
    first_of = calloc(ncells + 2, sizeof(int));
    rows_by_top = malloc(sizeof(int) * (nrows + 1));
    for (int r = 0; r < nrows; r++) first_of[topcell[r] + 1]++;
    for (int c = 1; c <= ncells; c++) first_of[c] += first_of[c - 1];
    int *fill = calloc(ncells + 1, sizeof(int));
    for (int r = 0; r < nrows; r++) rows_by_top[first_of[topcell[r]] + fill[topcell[r]]++] = r;

    int d = 0, stop = 0;
    memset(cov[0], 0, sizeof(cov[0]));
    top[0] = highest_free(cov[0]);
    cursor[0] = top[0] >= 0 ? first_of[top[0]] : 0;
    nodes = 1;
    while (d >= 0 && !stop) {
        if (top[d] < 0) {                                   /* everything is covered */
            solutions++;
            if (first_only || solutions <= limit) {
                printf("SOL");
                for (int i = 0; i < d; i++) printf(" %d", pick[i]);
                printf("\n");
            }
            if (first_only) { stop = 1; break; }
            d--;
            if (d >= 0) used[cls[pick[d]] / 64] &= ~(1ULL << (cls[pick[d]] % 64));
            continue;
        }
        int advanced = 0;
        while (cursor[d] < first_of[top[d] + 1]) {
            int r = rows_by_top[cursor[d]++];
            int k = cls[r];
            if (used[k / 64] & (1ULL << (k % 64))) continue;
            const u64 *m = mask + (size_t)r * nw;
            int clash = 0;
            for (int w = 0; w < nw; w++) if (m[w] & cov[d][w]) { clash = 1; break; }
            if (clash) continue;
            if (d == 1 && nparts > 1 && (dealt++ % nparts) != part) continue;
            used[k / 64] |= 1ULL << (k % 64);
            pick[d] = r;
            for (int w = 0; w < nw; w++) cov[d + 1][w] = cov[d][w] | m[w];
            d++;
            top[d] = highest_free(cov[d]);
            cursor[d] = top[d] >= 0 ? first_of[top[d]] : 0;
            nodes++;
            advanced = 1;
            break;
        }
        if (!advanced) {                                    /* this level is exhausted */
            d--;
            if (d >= 0) used[cls[pick[d]] / 64] &= ~(1ULL << (cls[pick[d]] % 64));
        }
    }
    printf("RESULT solutions=%llu nodes=%llu complete=%d\n", solutions, nodes, stop ? 0 : 1);
    return 0;
}
