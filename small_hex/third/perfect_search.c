/* perfect_search.c -- the third search for perfect partitions (Observation 8.1 of the paper),
 * written from the definitions with no code of the two other programs, for ONE question on larger
 * hexagons: is there a perfect partition (defect 0)?  It differs from the window search below
 * (the mode "lb") in two points:
 *   (1) MAXN is 41 instead of 13, and the key of a congruence class has 8 bits per side
 *       instead of 5 (5 bits hold the sides only for n <= 15: without this the program stops
 *       on its own check "class with two areas", as it did for n = 22, 24, 28, 30);
 *   (2) with the mode "perfect", a box is kept only when its area, computed from its side
 *       tuple by the formula 2st - a^2 - d^2, divides 6 n^2 (a perfect partition uses one
 *       area); the cells of the kept boxes are then counted as before and must give the
 *       same area.  "N perfect" is "N lb 0" on those pieces.
 * Every other mode behaves as in the window search (the formula check then covers kept pieces
 * only when the mode is "perfect").
 *
 * The window search, written from the definitions:
 *
 * Lattice basis u = (1,0), v = (1/2, sqrt3/2); a lattice point is (A, B).
 * Unit triangles: up U(A,B) = conv{(A,B),(A+1,B),(A,B+1)}, down D(A,B) =
 * conv{(A+1,B),(A+1,B+1),(A,B+1)}.  hex(n) = {|A|,|B|,|A+B| <= n}: 6 n^2 cells.
 * A convex polyiamond is a convex polygon with edges on lattice lines, hence the
 * intersection of the supporting half-planes of its edges:
 *      l1 <= A <= h1,  l2 <= B <= h2,  l3 <= A+B <= h3,
 * and it is the union of the cells inside (a cell interior meets no lattice line).
 * Each such polygon has exactly one tight 6-tuple of bounds (min and max of A, B, A+B).
 * This description is cross-checked against the brute force over all subsets of hex(2)
 * (brute2.c) and against raw (non-tight) boxes here (mode "raw").
 *
 * Congruence: two cell sets are congruent when one of the 12 lattice isometries fixing the
 * origin, followed by a lattice translation, carries one onto the other.  Classes are
 * computed from the side tuple (cyclic shifts and reversal) and, in mode "classcheck",
 * directly from the cell sets under the 12 isometries; the two must agree.
 *
 * Modes:
 *   hexsearch N inv                    inventory: placements, classes, checks
 *   hexsearch N raw                    all raw boxes -> distinct cell sets (small N)
 *   hexsearch N classcheck             classes from cell sets vs classes from side tuples
 *   hexsearch N win B                  windows [A, A+B] that pass the area check
 *   hexsearch N lb B [A0 A1]           exhaustive search of every window passing the check
 *   hexsearch_perfect N perfect        the same for defect 0, on the pieces whose area divides 6 n^2
 *   hexsearch N count B                every partition of defect exactly B (printed)
 *   hexsearch N free B [R]             no window, no area check: defect <= B (<= R pieces)
 *   hexsearch N dr R                   min defect for exactly r pieces, r = 2..R
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

#define MAXN 41
#define MAXCELLS (6*MAXN*MAXN)
#define MAXW ((MAXCELLS+63)/64)

static int n, NC, NW;
static int cid[2][2*MAXN+2][2*MAXN+2];
static int cA[MAXCELLS], cB[MAXCELLS], cT[MAXCELLS];
static uint64_t FULLM[MAXW];

typedef struct { signed char b[6]; short area; short mincell; int cls; } Piece;
static Piece *P; static long NP, PCAP;
static int NCLS;
static int cntArea[MAXCELLS+2];      /* classes of each area (the hexagon itself left out) */
static uint64_t *clsKey;             /* sorted canonical side-tuple keys (64 bits: 8 per side) */

static inline int imin(int a,int b){return a<b?a:b;}
static inline int imax(int a,int b){return a>b?a:b;}
static double now(void){ struct timespec ts; clock_gettime(CLOCK_MONOTONIC,&ts); return ts.tv_sec+ts.tv_nsec*1e-9; }

static int inhex(int A,int B){ return abs(A)<=n && abs(B)<=n && abs(A+B)<=n; }

static void build_cells(void){
    NC=0;
    memset(cid,-1,sizeof cid);
    for(int B=-n;B<n;B++) for(int A=-n;A<n;A++) for(int t=0;t<2;t++){
        int ok;
        if(t==0) ok = inhex(A,B)&&inhex(A+1,B)&&inhex(A,B+1);
        else     ok = inhex(A+1,B)&&inhex(A+1,B+1)&&inhex(A,B+1);
        if(!ok) continue;
        cid[t][A+n][B+n]=NC; cA[NC]=A; cB[NC]=B; cT[NC]=t; NC++;
    }
    if(NC!=6*n*n){ fprintf(stderr,"cell count %d != 6n^2\n",NC); exit(1);}
    NW=(NC+63)/64;
    memset(FULLM,0,sizeof FULLM);
    for(int c=0;c<NC;c++) FULLM[c>>6] |= 1ULL<<(c&63);
}

/* cells of the box, as a mask; returns the number of cells */
static int box_mask(const signed char *b, uint64_t *m, int *minc){
    int l1=b[0],h1=b[1],l2=b[2],h2=b[3],l3=b[4],h3=b[5], cnt=0, mc=1<<30;
    if(m) memset(m,0,sizeof(uint64_t)*NW);
    for(int B=l2;B<h2;B++) for(int A=l1;A<h1;A++){
        int s=A+B;
        if(l3<=s && s+1<=h3){ int c=cid[0][A+n][B+n]; if(c<0){fprintf(stderr,"cell outside\n");exit(1);} cnt++; if(c<mc)mc=c; if(m) m[c>>6]|=1ULL<<(c&63); }
        if(l3<=s+1 && s+2<=h3){ int c=cid[1][A+n][B+n]; if(c<0){fprintf(stderr,"cell outside\n");exit(1);} cnt++; if(c<mc)mc=c; if(m) m[c>>6]|=1ULL<<(c&63); }
    }
    if(minc) *minc=mc;
    return cnt;
}

static void sides(const signed char *b, int s[6]){
    int l1=b[0],h1=b[1],l2=b[2],h2=b[3],l3=b[4],h3=b[5];
    s[0]=imin(h1,h3-l2)-imax(l1,l3-l2);   /* on B=l2,   direction ( 1, 0) */
    s[1]=imin(h2,h3-h1)-imax(l2,l3-h1);   /* on A=h1,   direction ( 0, 1) */
    s[2]=imin(h1,h3-l2)-imax(l1,h3-h2);   /* on A+B=h3, direction (-1, 1) */
    s[3]=imin(h1,h3-h2)-imax(l1,l3-h2);   /* on B=h2,   direction (-1, 0) */
    s[4]=imin(h2,h3-l1)-imax(l2,l3-l1);   /* on A=l1,   direction ( 0,-1) */
    s[5]=imin(h1,l3-l2)-imax(l1,l3-h2);   /* on A+B=l3, direction ( 1,-1) */
}
static uint64_t canon_key(const int s[6]){
    /* 8 bits per side instead of 5: the sides go up to 2n = 82 here (5 bits hold them only for n <= 15) */
    uint64_t best=~0ULL;
    for(int r=0;r<6;r++) for(int f=0;f<2;f++){
        uint64_t k=0;
        for(int i=0;i<6;i++){ int v = f? s[((r-i)%6+6)%6] : s[(r+i)%6]; if(v<0||v>255){fprintf(stderr,"side out of range\n");exit(1);} k=(k<<8)|(uint64_t)v; }
        if(k<best) best=k;
    }
    return best;
}
static int cmp_u32(const void*a,const void*b){ uint64_t x=*(const uint64_t*)a,y=*(const uint64_t*)b; return x<y?-1:x>y; }

static void add_piece(const signed char *b,int area,int minc){
    if(NP==PCAP){ PCAP=PCAP?PCAP*2:1<<16; P=realloc(P,PCAP*sizeof(Piece)); if(!P){perror("realloc");exit(1);} }
    memcpy(P[NP].b,b,6); P[NP].area=(short)area; P[NP].mincell=(short)minc; P[NP].cls=-1; NP++;
}

static int DIVONLY=0;                /* mode "perfect": only the areas that divide 6 n^2 */
static void build_pieces(int verbose){
    long formula_bad=0, zero=0;
    for(int l1=-n;l1<n;l1++) for(int h1=l1+1;h1<=n;h1++)
    for(int l2=-n;l2<n;l2++) for(int h2=l2+1;h2<=n;h2++){
        int lo3=imax(-n,l1+l2), hi3=imin(n,imin(l1+h2,h1+l2));
        int lo4=imax(-n,imax(l1+h2,h1+l2)), hi4=imin(n,h1+h2);
        for(int l3=lo3;l3<=hi3;l3++) for(int h3=imax(lo4,l3+1);h3<=hi4;h3++){
            signed char b[6]={(signed char)l1,(signed char)h1,(signed char)l2,(signed char)h2,(signed char)l3,(signed char)h3};
            if(DIVONLY){                       /* area from the side tuple first, then the divisor test */
                int q[6]; sides(b,q);
                int fa=2*(q[0]+q[1])*(q[2]+q[3])-q[0]*q[0]-q[3]*q[3];
                if(fa<=0 || NC%fa!=0) continue;
            }
            int minc; int area=box_mask(b,NULL,&minc);
            if(area==0){ zero++; continue; }
            int s[6]; sides(b,s);
            for(int i=0;i<6;i++) if(s[i]<0){ fprintf(stderr,"negative side\n"); exit(1);}
            int S=s[0]+s[1], T=s[2]+s[3];
            if(s[0]+s[1]!=s[3]+s[4] || s[1]+s[2]!=s[4]+s[5]) { fprintf(stderr,"closure fails\n"); exit(1);}
            if(2*S*T-s[0]*s[0]-s[3]*s[3]!=area) formula_bad++;
            if(area==NC) continue;                 /* the hexagon itself is not a piece */
            add_piece(b,area,minc);
        }
    }
    /* classes */
    uint64_t *keys=malloc(NP*sizeof(uint64_t));
    for(long i=0;i<NP;i++){ int s[6]; sides(P[i].b,s); keys[i]=canon_key(s); }
    clsKey=malloc(NP*sizeof(uint64_t)); memcpy(clsKey,keys,NP*sizeof(uint64_t));
    qsort(clsKey,NP,sizeof(uint64_t),cmp_u32);
    NCLS=0; for(long i=0;i<NP;i++) if(i==0||clsKey[i]!=clsKey[i-1]) clsKey[NCLS++]=clsKey[i];
    int *clsArea=malloc(NCLS*sizeof(int)); for(int i=0;i<NCLS;i++) clsArea[i]=-1;
    for(long i=0;i<NP;i++){
        uint64_t *q=bsearch(&keys[i],clsKey,NCLS,sizeof(uint64_t),cmp_u32);
        int c=(int)(q-clsKey); P[i].cls=c;
        if(clsArea[c]<0) clsArea[c]=P[i].area; else if(clsArea[c]!=P[i].area){ fprintf(stderr,"class with two areas\n"); exit(1);}
    }
    memset(cntArea,0,sizeof cntArea);
    for(int c=0;c<NCLS;c++) cntArea[clsArea[c]]++;
    free(keys); free(clsArea);
    if(verbose) printf("hex(%d): %d cells; %ld convex polyiamonds placed inside (the hexagon left out), %d congruence classes; area formula 2st-a^2-d^2 wrong on %ld pieces; %ld tight tuples with no cell\n",n,NC,NP,NCLS,formula_bad,zero);
}

/* ---- area check: is NC a sum of areas of [lo,hi], area a used at most cntArea[a] times ---- */
static int possible(int lo,int hi){
    static unsigned char reach[MAXCELLS+2], nx[MAXCELLS+2];
    memset(reach,0,NC+1); reach[0]=1;
    for(int a=lo;a<=hi && a<NC;a++){
        int c=cntArea[a]; if(!c) continue;
        memset(nx,0,NC+1);
        for(int s=0;s<=NC;s++) if(reach[s]) for(int x=0;x<=c && s+x*a<=NC;x++) nx[s+x*a]=1;
        memcpy(reach,nx,NC+1);
    }
    return reach[NC];
}

/* ---- window search ---- */
typedef struct { uint64_t m[MAXW]; int cls; int area; int w1; long id; } WP;
static WP *wp; static long NWP; static long *bstart;   /* bucket by lowest cell */
static uint64_t cov[MAXW]; static unsigned char *usedc; static unsigned long long nodes;
static long stackp[MAXCELLS]; static int depth;
static int MODE_COUNT, WLO; static unsigned long long nsol; static int PRINT_SOL;
static double tlimit_end=0; static int timed_out=0;

static int cmp_wp(const void*a,const void*b){ const WP*x=a,*y=b; int cx=P[x->id].mincell, cy=P[y->id].mincell; if(cx!=cy) return cx<cy?-1:1; if(x->area!=y->area) return x->area<y->area?-1:1; return x->id<y->id?-1:(x->id>y->id); }

static void build_window(int lo,int hi){
    long cnt=0; for(long i=0;i<NP;i++) if(P[i].area>=lo&&P[i].area<=hi) cnt++;
    wp=realloc(wp,(cnt+1)*sizeof(WP)); NWP=0;
    for(long i=0;i<NP;i++) if(P[i].area>=lo&&P[i].area<=hi){
        WP *q=&wp[NWP++]; memset(q->m,0,sizeof q->m); box_mask(P[i].b,q->m,NULL); q->cls=P[i].cls; q->area=P[i].area; q->id=i;
        int w1=NW-1; while(w1>0&&q->m[w1]==0) w1--; q->w1=w1;
    }
    qsort(wp,NWP,sizeof(WP),cmp_wp);
    if(!bstart) bstart=malloc((MAXCELLS+2)*sizeof(long));
    long j=0; for(int c=0;c<=NC;c++){ while(j<NWP && P[wp[j].id].mincell<c) j++; bstart[c]=j; }
    bstart[NC+1-1]=bstart[NC]; /* no-op, clarity */
}

static void print_solution(void){
    printf("SOL");
    for(int d=0;d<depth;d++){ const Piece *p=&P[wp[stackp[d]].id]; printf(" %d,%d,%d,%d,%d,%d",p->b[0],p->b[1],p->b[2],p->b[3],p->b[4],p->b[5]); }
    printf("\n");
}

static unsigned char feasR[MAXCELLS+2]; static int USE_FEAS=0, remW;
static int PART=0, NPARTS=1; static unsigned long long splitcnt;
/* feasR[r] = 1 when r is a sum of areas of the window, area a used at most cntArea[a] times */
static void build_feas(int lo,int hi){
    static unsigned char nx[MAXCELLS+2];
    memset(feasR,0,NC+1); feasR[0]=1;
    for(int a=lo;a<=hi && a<NC;a++){
        int c=cntArea[a]; if(!c) continue;
        memset(nx,0,NC+1);
        for(int s=0;s<=NC;s++) if(feasR[s]) for(int x=0;x<=c && s+x*a<=NC;x++) nx[s+x*a]=1;
        memcpy(feasR,nx,NC+1);
    }
}
static int dfs(int w){
    while(w<NW && cov[w]==FULLM[w]) w++;
    if(w==NW){
        if(MODE_COUNT){
            int mn=1<<30; for(int d=0;d<depth;d++){ int a=wp[stackp[d]].area; if(a<mn) mn=a; }
            if(mn==WLO){ nsol++; if(PRINT_SOL) print_solution(); }
            return 0;
        }
        nsol++; return 1;
    }
    int c=(w<<6)+__builtin_ctzll(~cov[w]&FULLM[w]);
    for(long i=bstart[c];i<bstart[c+1];i++){
        WP *p=&wp[i];
        if(usedc[p->cls]) continue;
        int ok=1; for(int k=w;k<=p->w1;k++) if(p->m[k]&cov[k]){ok=0;break;}
        if(!ok) continue;
        if(USE_FEAS && !feasR[remW-p->area]) continue;
        if(depth==1 && NPARTS>1){ if((splitcnt++)%NPARTS!=(unsigned long long)PART) continue; }
        nodes++;
        for(int k=w;k<=p->w1;k++) cov[k]|=p->m[k];
        usedc[p->cls]=1; stackp[depth++]=i; remW-=p->area;
        int r=dfs(w);
        if(r) return 1;
        remW+=p->area; depth--; usedc[p->cls]=0;
        for(int k=w;k<=p->w1;k++) cov[k]&=~p->m[k];
    }
    return 0;
}

/* ---- no-window search: all pieces, running spread <= BND, at most RMAX pieces ---- */
static int BND, RMAX, curmin, curmax, remaining;
static int best_r[64]; static int EXACT_R;   /* dr mode: exactly EXACT_R pieces, no bound */
static unsigned long long leaves;

static int dfs_free(int w){
    while(w<NW && cov[w]==FULLM[w]) w++;
    if(w==NW){ leaves++; return 1; }
    if(depth>=RMAX) return 0;
    int c=(w<<6)+__builtin_ctzll(~cov[w]&FULLM[w]);
    int last=(depth+1==RMAX);
    for(long i=bstart[c];i<bstart[c+1];i++){
        WP *p=&wp[i];
        if(p->area>remaining) break;                  /* sorted by area inside a bucket */
        if(last && p->area!=remaining) continue;
        int nmin=p->area<curmin?p->area:curmin, nmax=p->area>curmax?p->area:curmax;
        if(nmax-nmin>BND) continue;
        if(usedc[p->cls]) continue;
        int ok=1; for(int k=w;k<=p->w1;k++) if(p->m[k]&cov[k]){ok=0;break;}
        if(!ok) continue;
        nodes++;
        int omin=curmin, omax=curmax;
        for(int k=w;k<=p->w1;k++) cov[k]|=p->m[k];
        usedc[p->cls]=1; stackp[depth++]=i; curmin=nmin; curmax=nmax; remaining-=p->area;
        int r=dfs_free(w);
        if(r) return 1;
        remaining+=p->area; curmin=omin; curmax=omax; depth--; usedc[p->cls]=0;
        for(int k=w;k<=p->w1;k++) cov[k]&=~p->m[k];
    }
    return 0;
}

/* dr mode: every partition into at most RMAX pieces; best defect for each number of pieces */
static unsigned long long cnt_r[64];
static void dfs_dr(int w){
    while(w<NW && cov[w]==FULLM[w]) w++;
    if(w==NW){ int d=curmax-curmin; cnt_r[depth]++; if(d<best_r[depth]) best_r[depth]=d; return; }
    if(depth>=RMAX) return;
    int c=(w<<6)+__builtin_ctzll(~cov[w]&FULLM[w]);
    int last=(depth+1==RMAX);
    for(long i=bstart[c];i<bstart[c+1];i++){
        WP *p=&wp[i];
        if(p->area>remaining) break;
        if(last && p->area!=remaining) continue;
        if(usedc[p->cls]) continue;
        int ok=1; for(int k=w;k<=p->w1;k++) if(p->m[k]&cov[k]){ok=0;break;}
        if(!ok) continue;
        nodes++;
        int omin=curmin, omax=curmax;
        for(int k=w;k<=p->w1;k++) cov[k]|=p->m[k];
        usedc[p->cls]=1; stackp[depth++]=i; if(p->area<curmin)curmin=p->area; if(p->area>curmax)curmax=p->area; remaining-=p->area;
        dfs_dr(w);
        remaining+=p->area; curmin=omin; curmax=omax; depth--; usedc[p->cls]=0;
        for(int k=w;k<=p->w1;k++) cov[k]&=~p->m[k];
    }
}

/* ---- classes from the cell sets themselves (definition), for the cross-check ---- */
typedef struct { int x,y; } Pt;
static int cmp_pt(const void*a,const void*b){ const Pt*p=a,*q=b; if(p->x!=q->x) return p->x<q->x?-1:1; return p->y<q->y?-1:(p->y>q->y); }
static int floordiv3(int v){ return v>=0? v/3 : -((-v+2)/3); }
static uint64_t cellset_canon_hash(const signed char *b){
    static Pt base[MAXCELLS], tr[MAXCELLS], bestv[MAXCELLS];
    int l1=b[0],h1=b[1],l2=b[2],h2=b[3],l3=b[4],h3=b[5], k=0;
    for(int B=l2;B<h2;B++) for(int A=l1;A<h1;A++){
        int s=A+B;
        if(l3<=s && s+1<=h3){ base[k].x=3*A+1; base[k].y=3*B+1; k++; }
        if(l3<=s+1 && s+2<=h3){ base[k].x=3*A+2; base[k].y=3*B+2; k++; }
    }
    int have=0;
    for(int g=0;g<12;g++){
        for(int i=0;i<k;i++){
            int x=base[i].x,y=base[i].y;
            if(g>=6){ int t=x; x=y; y=t; }                 /* reflection (A,B)->(B,A) */
            for(int r=0;r<g%6;r++){ int nx=-y, ny=x+y; x=nx; y=ny; }   /* rotation by 60 degrees */
            tr[i].x=x; tr[i].y=y;
        }
        qsort(tr,k,sizeof(Pt),cmp_pt);
        int dx=3*floordiv3(tr[0].x), dy=3*floordiv3(tr[0].y);
        for(int i=0;i<k;i++){ tr[i].x-=dx; tr[i].y-=dy; }
        int better=!have;
        if(have){ for(int i=0;i<k;i++){ int c=cmp_pt(&tr[i],&bestv[i]); if(c<0){better=1;break;} if(c>0)break; } }
        if(better){ memcpy(bestv,tr,k*sizeof(Pt)); have=1; }
    }
    uint64_t h=1469598103934665603ULL ^ (uint64_t)k;
    for(int i=0;i<k;i++){ h=(h^(uint64_t)(uint32_t)bestv[i].x)*1099511628211ULL; h=(h^(uint64_t)(uint32_t)bestv[i].y)*1099511628211ULL; h^=h>>29; }
    return h;
}
typedef struct { uint64_t h; int cls; } HC;
static int cmp_hc(const void*a,const void*b){ const HC*x=a,*y=b; if(x->h!=y->h) return x->h<y->h?-1:1; return x->cls<y->cls?-1:(x->cls>y->cls); }

static int cmpm(const void*a,const void*b){ return memcmp(a,b,sizeof(uint64_t)*MAXW); }

int main(int argc,char**argv){
    if(argc<3){ fprintf(stderr,"usage\n"); return 2; }
    n=atoi(argv[1]); const char*mode=argv[2];
    if(n<1||n>MAXN){ fprintf(stderr,"n out of range\n"); return 2; }
    double t0=now();
    build_cells();
    if(!strcmp(mode,"raw")){
        /* every box, tight or not: number of distinct non-empty cell sets */
        uint64_t (*ms)[MAXW]=NULL; long cnt=0,cap=0;
        for(int l1=-n;l1<n;l1++) for(int h1=l1+1;h1<=n;h1++) for(int l2=-n;l2<n;l2++) for(int h2=l2+1;h2<=n;h2++)
        for(int l3=-n;l3<n;l3++) for(int h3=l3+1;h3<=n;h3++){
            signed char b[6]={(signed char)l1,(signed char)h1,(signed char)l2,(signed char)h2,(signed char)l3,(signed char)h3};
            uint64_t m[MAXW]; memset(m,0,sizeof m);
            /* cells by the definition: all three vertices inside the box */
            int k=0;
            for(int c=0;c<NC;c++){
                int A=cA[c],B=cB[c],ok;
                int vx[3],vy[3];
                if(cT[c]==0){ vx[0]=A;vy[0]=B;vx[1]=A+1;vy[1]=B;vx[2]=A;vy[2]=B+1; }
                else { vx[0]=A+1;vy[0]=B;vx[1]=A+1;vy[1]=B+1;vx[2]=A;vy[2]=B+1; }
                ok=1; for(int j=0;j<3;j++) if(vx[j]<l1||vx[j]>h1||vy[j]<l2||vy[j]>h2||vx[j]+vy[j]<l3||vx[j]+vy[j]>h3) ok=0;
                if(ok){ m[c>>6]|=1ULL<<(c&63); k++; }
            }
            if(!k) continue;
            if(cnt==cap){ cap=cap?cap*2:1<<14; ms=realloc(ms,cap*sizeof *ms); }
            memcpy(ms[cnt++],m,sizeof m);
        }
        qsort(ms,cnt,sizeof *ms,cmpm);
        long d=0; for(long i=0;i<cnt;i++) if(i==0||memcmp(ms[i],ms[i-1],sizeof(uint64_t)*MAXW)) d++;
        printf("hex(%d): %ld raw boxes with at least one cell, %ld distinct cell sets (the hexagon included)\n",n,cnt,d);
        return 0;
    }
    if(!strcmp(mode,"perfect")) DIVONLY=1;
    build_pieces(1);
    usedc=calloc(NCLS+1,1);
    if(!strcmp(mode,"inv")){
        printf("  classes by area (area:count), areas with at least one class: ");
        int shown=0; for(int a=1;a<NC;a++) if(cntArea[a]){ if(shown<40) printf("%d:%d ",a,cntArea[a]); shown++; }
        printf("... (%d areas)\n",shown);
        return 0;
    }
    if(!strcmp(mode,"classcheck")){
        HC *hc=malloc(NP*sizeof(HC));
        for(long i=0;i<NP;i++){ hc[i].h=cellset_canon_hash(P[i].b); hc[i].cls=P[i].cls; }
        qsort(hc,NP,sizeof(HC),cmp_hc);
        long nh=0, bad=0; int *seen=calloc(NCLS,sizeof(int));
        for(long i=0;i<NP;i++){
            if(i==0||hc[i].h!=hc[i-1].h){ nh++; if(seen[hc[i].cls]) bad++; seen[hc[i].cls]=1; }
            else if(hc[i].cls!=hc[i-1].cls) bad++;
        }
        printf("hex(%d): classes from the cell sets under the 12 isometries: %ld; from the side tuples: %d; disagreements: %ld\n",n,nh,NCLS,bad);
        return 0;
    }
    if(!strcmp(mode,"win")){
        int B=atoi(argv[3]); int cnt=0;
        printf("hex(%d), defect <= %d: windows passing the area check, by smallest area:",n,B);
        for(int A=1;A<NC;A++) if(possible(A,A+B)){ printf(" %d",A); cnt++; }
        printf("\n  %d of %d windows pass, %d are ruled out\n",cnt,NC-1,NC-1-cnt);
        return 0;
    }
    if(!strcmp(mode,"lb")||!strcmp(mode,"count")||!strcmp(mode,"perfect")){
        int B=DIVONLY?0:atoi(argv[3]); int A0=1,A1=NC-1;
        if(argc>=6){ A0=atoi(argv[4]); A1=atoi(argv[5]); }
        if(argc>=7) USE_FEAS=atoi(argv[6]);
        if(argc>=9){ PART=atoi(argv[7]); NPARTS=atoi(argv[8]); }
        MODE_COUNT=!strcmp(mode,"count"); PRINT_SOL=MODE_COUNT;
        int searched=0, excluded=0, withcover=0; unsigned long long totnodes=0, totsol=0;
        for(int A=1;A<NC;A++){
            if(!possible(A,A+B)){ excluded++; continue; }
            if(A<A0||A>A1) continue;
            double tw=now();
            build_window(A,A+B);
            memset(cov,0,sizeof cov); memset(usedc,0,NCLS+1); depth=0; nodes=0; nsol=0; WLO=A; remW=NC; splitcnt=0;
            if(USE_FEAS) build_feas(A,A+B);
            int r=dfs(0);
            searched++; totnodes+=nodes; totsol+=nsol;
            if(MODE_COUNT){ if(nsol) printf("  window %d..%d: %ld placed pieces, %llu partitions with smallest area %d, %llu nodes (%.1fs)\n",A,A+B,NWP,nsol,A,nodes,now()-tw); }
            else {
                printf("  window %d..%d: %ld placed pieces, %s, %llu nodes (%.1fs)\n",A,A+B,NWP,r?"COVER FOUND":"no cover",nodes,now()-tw);
                if(r){ withcover++; printf("    areas:"); for(int d=0;d<depth;d++) printf(" %d",wp[stackp[d]].area); printf("\n    "); print_solution(); }
            }
            fflush(stdout);
        }
        if(MODE_COUNT) printf("hex(%d), defect exactly %d (given that no smaller defect exists): %llu partitions as placed; %d windows searched, %llu nodes (%.1fs)\n",n,B,totsol,searched,totnodes,now()-t0);
        else printf("hex(%d), defect <= %d: %d windows ruled out by the area check, %d searched [A in %d..%d]%s part %d of %d, %d with a cover, %llu nodes (%.1fs)\n",n,B,excluded,searched,A0,A1,USE_FEAS?" (remaining-area test on)":"",PART,NPARTS,withcover,totnodes,now()-t0);
        return 0;
    }
    if(!strcmp(mode,"free")||!strcmp(mode,"dr")){
        build_window(1,NC-1);
        if(!strcmp(mode,"free")){
            BND=atoi(argv[3]); RMAX=argc>=5?atoi(argv[4]):MAXCELLS;
            memset(cov,0,sizeof cov); memset(usedc,0,NCLS+1); depth=0; nodes=0; curmin=1<<30; curmax=0; remaining=NC; leaves=0;
            int r=dfs_free(0);
            printf("hex(%d), no window, no area check, spread <= %d, at most %d pieces: %s, %llu nodes (%.1fs)\n",n,BND,RMAX,r?"ACHIEVED":"impossible",nodes,now()-t0);
            if(r){ printf("    areas:"); for(int d=0;d<depth;d++) printf(" %d",wp[stackp[d]].area); printf("\n    "); print_solution(); }
            return 0;
        }
        RMAX=atoi(argv[3]);
        for(int r=0;r<64;r++){ best_r[r]=1<<30; cnt_r[r]=0; }
        memset(cov,0,sizeof cov); memset(usedc,0,NCLS+1); depth=0; nodes=0; curmin=1<<30; curmax=0; remaining=NC;
        dfs_dr(0);
        printf("hex(%d), every partition into at most %d pairwise non-congruent convex pieces (%llu nodes, %.1fs):\n",n,RMAX,nodes,now()-t0);
        for(int r=2;r<=RMAX;r++){ if(cnt_r[r]) printf("  r = %d: %llu partitions as placed, minimum defect %d\n",r,cnt_r[r],best_r[r]); else printf("  r = %d: no partition\n",r); }
        return 0;
    }
    fprintf(stderr,"unknown mode\n"); return 2;
}
