/* lowcell.c -- exact cover of a board by pieces, at most one piece per class.
 *
 *   lowcell INSTANCE [first|count] [LIMIT [PART NPARTS]]
 *
 * INSTANCE (text):  NCELLS NCLASSES NROWS, then one line per row:  CLASS K c1 ... cK
 * (a row is a placed piece: its class and its K cells, cells numbered 0..NCELLS-1).
 *
 * Method: depth-first search on bit masks. The lowest uncovered cell must be the lowest cell
 * of the piece that covers it (all lower cells are covered already), so at each node only the
 * rows whose lowest cell is that cell are tried. No heuristic, no arithmetic pruning.
 *
 * Output:  one line "SOL r1 r2 ..." (row numbers) per solution printed, then
 *          "RESULT solutions=<count> nodes=<count> complete=<0|1>".
 * Mode first stops at the first solution; mode count enumerates all of them (it prints them
 * while fewer than LIMIT have been printed; default 0).
 *
 * PART NPARTS splits one search between NPARTS processes: the choices of the SECOND piece are
 * numbered in the order in which the search meets them, and process PART (0 <= PART < NPARTS)
 * explores only those whose number is PART modulo NPARTS. Every process meets them in the
 * same order, so the NPARTS processes together explore every branch exactly once: the search
 * is exhaustive when all of them end with complete=1.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

/* the sizes can be raised at compile time, for boards of more than 1024 cells (hex(n), n >= 14):
 *   cc -O2 -DMAXW=40 -DMAXCW=1024 -o lowcell_big lowcell.c                                    */
#ifndef MAXW
#define MAXW 16                      /* up to 1024 cells   */
#endif
#ifndef MAXCW
#define MAXCW 256                    /* up to 16384 classes */
#endif

static int ncells, nclasses, nrows, W, CW;
static uint64_t *rmask;              /* nrows * W */
static int *rclass;
static int *bucket_start, *bucket_rows;   /* rows grouped by lowest cell */
static uint64_t full[MAXW];
static uint64_t nodes = 0, solutions = 0, print_limit = 0;
static int mode_first = 1, stop = 0;
static int stack[4096], depth = 0;
static uint64_t part = 0, nparts = 1, split_counter = 0;

static void rec(const uint64_t *covered, uint64_t *used) {
    nodes++;
    int c = -1;
    for (int w = 0; w < W; w++) {
        uint64_t freew = ~covered[w] & full[w];
        if (freew) { c = w * 64 + __builtin_ctzll(freew); break; }
    }
    if (c < 0) {
        solutions++;
        if (mode_first || solutions <= print_limit) {
            printf("SOL");
            for (int i = 0; i < depth; i++) printf(" %d", stack[i]);
            printf("\n");
        }
        if (mode_first) stop = 1;
        return;
    }
    uint64_t next[MAXW];
    for (int b = bucket_start[c]; b < bucket_start[c + 1]; b++) {
        int r = bucket_rows[b];
        int k = rclass[r];
        if (used[k >> 6] >> (k & 63) & 1) continue;
        const uint64_t *m = rmask + (size_t)r * W;
        int clash = 0;
        for (int w = 0; w < W; w++) if (m[w] & covered[w]) { clash = 1; break; }
        if (clash) continue;
        if (depth == 1 && nparts > 1 && (split_counter++ % nparts) != part) continue;
        for (int w = 0; w < W; w++) next[w] = covered[w] | m[w];
        used[k >> 6] |= 1ULL << (k & 63);
        stack[depth++] = r;
        rec(next, used);
        depth--;
        used[k >> 6] &= ~(1ULL << (k & 63));
        if (stop) return;
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: lowcell INSTANCE [first|count] [LIMIT]\n"); return 2; }
    if (argc > 2 && strcmp(argv[2], "count") == 0) mode_first = 0;
    if (argc > 3) print_limit = strtoull(argv[3], NULL, 10);
    if (argc > 5) {
        part = strtoull(argv[4], NULL, 10); nparts = strtoull(argv[5], NULL, 10);
        if (nparts < 1 || part >= nparts) { fprintf(stderr, "bad PART NPARTS\n"); return 2; }
    }
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 2; }
    if (fscanf(f, "%d %d %d", &ncells, &nclasses, &nrows) != 3) return 2;
    W = (ncells + 63) / 64; CW = (nclasses + 63) / 64;
    if (W > MAXW || CW > MAXCW) { fprintf(stderr, "instance too large\n"); return 2; }
    rmask = calloc((size_t)nrows * W + 1, sizeof(uint64_t));
    rclass = malloc(sizeof(int) * (nrows + 1));
    int *low = malloc(sizeof(int) * (nrows + 1));
    for (int r = 0; r < nrows; r++) {
        int k;
        if (fscanf(f, "%d %d", &rclass[r], &k) != 2) return 2;
        if (rclass[r] < 0 || rclass[r] >= nclasses || k < 1) return 2;
        low[r] = ncells;
        for (int i = 0; i < k; i++) {
            int c;
            if (fscanf(f, "%d", &c) != 1 || c < 0 || c >= ncells) return 2;
            if (rmask[(size_t)r * W + (c >> 6)] >> (c & 63) & 1) return 2;   /* repeated cell */
            rmask[(size_t)r * W + (c >> 6)] |= 1ULL << (c & 63);
            if (c < low[r]) low[r] = c;
        }
    }
    fclose(f);
    bucket_start = calloc(ncells + 2, sizeof(int));
    bucket_rows = malloc(sizeof(int) * (nrows + 1));
    for (int r = 0; r < nrows; r++) bucket_start[low[r] + 1]++;
    for (int c = 0; c < ncells; c++) bucket_start[c + 1] += bucket_start[c];
    int *fill = calloc(ncells + 1, sizeof(int));
    for (int r = 0; r < nrows; r++) bucket_rows[bucket_start[low[r]] + fill[low[r]]++] = r;
    for (int w = 0; w < W; w++) full[w] = 0;
    for (int c = 0; c < ncells; c++) full[c >> 6] |= 1ULL << (c & 63);
    uint64_t covered[MAXW] = {0}, used[MAXCW] = {0};
    rec(covered, used);
    printf("RESULT solutions=%llu nodes=%llu complete=%d\n",
           (unsigned long long)solutions, (unsigned long long)nodes, stop ? 0 : 1);
    return 0;
}
