/* dlx.c -- exact cover with primary and secondary columns (Knuth's Algorithm X, dancing links).
 *
 *   dlx INSTANCE [first|count] [LIMIT [PART NPARTS]]
 *
 * INSTANCE (text):  NCELLS NCLASSES NROWS, then one line per row:  CLASS K c1 ... cK
 * The cells are the primary columns (each covered exactly once); the classes are secondary
 * columns (each covered at most once), so a solution uses at most one piece per class.
 *
 * Branching: the primary column with the fewest remaining rows.
 *
 * Output:  one line "SOL r1 r2 ..." (row numbers) per solution printed, then
 *          "RESULT solutions=<count> nodes=<count> complete=<0|1>".
 * Same conventions as lowcell.c, with which it shares no code and no search order.
 *
 * PART NPARTS splits one search between NPARTS processes, as in lowcell.c: the choices of the
 * SECOND row are numbered in the order in which the search meets them (the same order in every
 * process, since the search is deterministic), and process PART explores only those whose
 * number is PART modulo NPARTS. Together the processes explore every branch exactly once.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int *L, *R, *U, *D, *COL, *ROW, *SIZE;
static int ncells, nclasses, nrows, root;
static unsigned long long nodes = 0, solutions = 0, print_limit = 0;
static int mode_first = 1, stop = 0;
static int stack[4096], depth = 0;
static unsigned long long part = 0, nparts = 1, split_counter = 0;

static void cover(int c) {
    L[R[c]] = L[c]; R[L[c]] = R[c];
    for (int i = D[c]; i != c; i = D[i])
        for (int j = R[i]; j != i; j = R[j]) {
            U[D[j]] = U[j]; D[U[j]] = D[j]; SIZE[COL[j]]--;
        }
}

static void uncover(int c) {
    for (int i = U[c]; i != c; i = U[i])
        for (int j = L[i]; j != i; j = L[j]) {
            SIZE[COL[j]]++; U[D[j]] = j; D[U[j]] = j;
        }
    L[R[c]] = c; R[L[c]] = c;
}

static void search(void) {
    nodes++;
    if (R[root] == root) {
        solutions++;
        if (mode_first || solutions <= print_limit) {
            printf("SOL");
            for (int i = 0; i < depth; i++) printf(" %d", stack[i]);
            printf("\n");
        }
        if (mode_first) stop = 1;
        return;
    }
    int c = R[root];
    for (int j = R[root]; j != root; j = R[j]) if (SIZE[j] < SIZE[c]) c = j;
    if (SIZE[c] == 0) return;
    cover(c);
    for (int r = D[c]; r != c; r = D[r]) {
        if (depth == 1 && nparts > 1 && (split_counter++ % nparts) != part) continue;
        stack[depth++] = ROW[r];
        for (int j = R[r]; j != r; j = R[j]) cover(COL[j]);
        search();
        for (int j = L[r]; j != r; j = L[j]) uncover(COL[j]);
        depth--;
        if (stop) break;
    }
    uncover(c);
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: dlx INSTANCE [first|count] [LIMIT]\n"); return 2; }
    if (argc > 2 && strcmp(argv[2], "count") == 0) mode_first = 0;
    if (argc > 3) print_limit = strtoull(argv[3], NULL, 10);
    if (argc > 5) {
        part = strtoull(argv[4], NULL, 10); nparts = strtoull(argv[5], NULL, 10);
        if (nparts < 1 || part >= nparts) { fprintf(stderr, "bad PART NPARTS\n"); return 2; }
    }
    FILE *f = fopen(argv[1], "r");
    if (!f) { perror(argv[1]); return 2; }
    if (fscanf(f, "%d %d %d", &ncells, &nclasses, &nrows) != 3) return 2;
    int ncols = ncells + nclasses;
    /* first pass: count the nodes */
    long pos = ftell(f);
    long total = 0;
    for (int r = 0; r < nrows; r++) {
        int k, cl, c;
        if (fscanf(f, "%d %d", &cl, &k) != 2) return 2;
        for (int i = 0; i < k; i++) if (fscanf(f, "%d", &c) != 1) return 2;
        total += k + 1;
    }
    fseek(f, pos, SEEK_SET);
    long n = ncols + 1 + total + 1;
    L = malloc(n * sizeof(int)); R = malloc(n * sizeof(int)); U = malloc(n * sizeof(int));
    D = malloc(n * sizeof(int)); COL = malloc(n * sizeof(int)); ROW = malloc(n * sizeof(int));
    SIZE = calloc(ncols + 2, sizeof(int));
    /* headers: column j is node j + 1; the root is node 0; only the cells are linked to it */
    root = 0;
    for (int j = 0; j <= ncols; j++) { U[j] = D[j] = j; COL[j] = j; ROW[j] = -1; L[j] = R[j] = j; }
    int prev = root;
    for (int j = 1; j <= ncells; j++) { L[j] = prev; R[prev] = j; prev = j; }
    R[prev] = root; L[root] = prev;
    int next = ncols + 1;
    char *seen = calloc(ncols + 2, 1);
    for (int r = 0; r < nrows; r++) {
        int k, cl;
        if (fscanf(f, "%d %d", &cl, &k) != 2) return 2;
        if (cl < 0 || cl >= nclasses || k < 1) return 2;
        int first = -1;
        for (int i = 0; i <= k; i++) {
            int c;
            if (i < k) { if (fscanf(f, "%d", &c) != 1 || c < 0 || c >= ncells) return 2; c += 1; }
            else c = ncells + 1 + cl;
            if (seen[c] == 1) return 2;                     /* repeated cell in a row */
            seen[c] = 1;
            int x = next++;
            COL[x] = c; ROW[x] = r;
            U[x] = U[c]; D[x] = c; D[U[c]] = x; U[c] = x; SIZE[c]++;
            if (first < 0) { first = x; L[x] = R[x] = x; }
            else { L[x] = L[first]; R[x] = first; R[L[first]] = x; L[first] = x; }
        }
        for (int x = first;;) { seen[COL[x]] = 0; x = R[x]; if (x == first) break; }
    }
    fclose(f);
    search();
    printf("RESULT solutions=%llu nodes=%llu complete=%d\n", solutions, nodes, stop ? 0 : 1);
    return 0;
}
