/* nowindow.c -- is there a partition of the board into pieces, at most one per class, whose
 * areas all lie within a spread of B (largest - smallest <= B)?  No area window is fixed in
 * advance and no arithmetic test is made: one depth-first search over ALL partitions, which
 * only carries the smallest and the largest area used so far.
 *
 *   nowindow INSTANCE B
 *
 * INSTANCE (text):  NCELLS NCLASSES NROWS, then one line per row:  CLASS K c1 ... cK
 * (every placed piece of every area; the area of a row is K). The piece equal to the whole
 * board must not be in the file, so that every partition found has at least two pieces.
 * Search as in lowcell.c: the lowest uncovered cell is the lowest cell of the piece that
 * covers it. Stops at the first partition found.
 *
 * Output: "SOL r1 r2 ..." if a partition exists, then
 *         "RESULT solutions=<0|1> nodes=<count> complete=<0|1>".
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define MAXW 16
#define MAXCW 256

static int ncells, nclasses, nrows, W, B;
static uint64_t *rmask;
static int *rclass, *rarea;
static int *bucket_start, *bucket_rows;
static uint64_t full[MAXW];
static uint64_t nodes = 0;
static int found = 0;
static int stack[4096], depth = 0;

static void rec(const uint64_t *covered, uint64_t *used, int lo, int hi) {
    nodes++;
    int c = -1;
    for (int w = 0; w < W; w++) {
        uint64_t freew = ~covered[w] & full[w];
        if (freew) { c = w * 64 + __builtin_ctzll(freew); break; }
    }
    if (c < 0) {
        found = 1;
        printf("SOL");
        for (int i = 0; i < depth; i++) printf(" %d", stack[i]);
        printf("\n");
        return;
    }
    uint64_t next[MAXW];
    for (int b = bucket_start[c]; b < bucket_start[c + 1]; b++) {
        int r = bucket_rows[b];
        int a = rarea[r];
        int nlo = a < lo ? a : lo, nhi = a > hi ? a : hi;
        if (nhi - nlo > B) continue;
        int k = rclass[r];
        if (used[k >> 6] >> (k & 63) & 1) continue;
        const uint64_t *m = rmask + (size_t)r * W;
        int clash = 0;
        for (int w = 0; w < W; w++) if (m[w] & covered[w]) { clash = 1; break; }
        if (clash) continue;
        for (int w = 0; w < W; w++) next[w] = covered[w] | m[w];
        used[k >> 6] |= 1ULL << (k & 63);
        stack[depth++] = r;
        rec(next, used, nlo, nhi);
        depth--;
        used[k >> 6] &= ~(1ULL << (k & 63));
        if (found) return;
    }
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: nowindow INSTANCE B\n"); return 2; }
    B = atoi(argv[2]);
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 2; }
    if (fscanf(f, "%d %d %d", &ncells, &nclasses, &nrows) != 3) return 2;
    W = (ncells + 63) / 64;
    if (W > MAXW || (nclasses + 63) / 64 > MAXCW) { fprintf(stderr, "instance too large\n"); return 2; }
    rmask = calloc((size_t)nrows * W + 1, sizeof(uint64_t));
    rclass = malloc(sizeof(int) * (nrows + 1));
    rarea = malloc(sizeof(int) * (nrows + 1));
    int *low = malloc(sizeof(int) * (nrows + 1));
    for (int r = 0; r < nrows; r++) {
        int k;
        if (fscanf(f, "%d %d", &rclass[r], &k) != 2) return 2;
        if (rclass[r] < 0 || rclass[r] >= nclasses || k < 1 || k >= ncells) return 2;
        rarea[r] = k;
        low[r] = ncells;
        for (int i = 0; i < k; i++) {
            int c;
            if (fscanf(f, "%d", &c) != 1 || c < 0 || c >= ncells) return 2;
            if (rmask[(size_t)r * W + (c >> 6)] >> (c & 63) & 1) return 2;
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
    rec(covered, used, ncells, 0);
    printf("RESULT solutions=%d nodes=%llu complete=%d\n", found, (unsigned long long)nodes, found ? 0 : 1);
    return 0;
}
