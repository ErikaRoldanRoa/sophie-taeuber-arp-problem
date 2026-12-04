/* brute2.c -- every subset of the cells of hex(N) (N = 1 or 2), tested for convexity
 * from the definition: the union of the closed triangles is convex iff the area of the convex
 * hull of their vertices equals the number of cells (areas in units of half a lattice
 * parallelogram, integers).  Counts the convex subsets and their congruence classes (cell sets
 * under the 12 lattice isometries and translations). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
typedef struct { int x,y; } Pt;
static int n;
static int inhex(int A,int B){ return abs(A)<=n && abs(B)<=n && abs(A+B)<=n; }
static int cmp_pt(const void*a,const void*b){ const Pt*p=a,*q=b; if(p->x!=q->x) return p->x<q->x?-1:1; return p->y<q->y?-1:(p->y>q->y); }
static long cross(Pt o,Pt a,Pt b){ return (long)(a.x-o.x)*(b.y-o.y)-(long)(a.y-o.y)*(b.x-o.x); }
static int floordiv3(int v){ return v>=0? v/3 : -((-v+2)/3); }
int main(int argc,char**argv){
    n=atoi(argv[1]);
    Pt verts[64]; int nv=0; int vid[16][16];
    for(int A=-n;A<=n;A++) for(int B=-n;B<=n;B++) if(inhex(A,B)){ verts[nv].x=A; verts[nv].y=B; nv++; }
    qsort(verts,nv,sizeof(Pt),cmp_pt);
    for(int i=0;i<nv;i++) vid[verts[i].x+n][verts[i].y+n]=i;
    int nc=0; uint32_t cellv[64]; Pt cen[64];
    for(int B=-n;B<n;B++) for(int A=-n;A<n;A++) for(int t=0;t<2;t++){
        int vx[3],vy[3];
        if(t==0){ vx[0]=A;vy[0]=B;vx[1]=A+1;vy[1]=B;vx[2]=A;vy[2]=B+1; }
        else { vx[0]=A+1;vy[0]=B;vx[1]=A+1;vy[1]=B+1;vx[2]=A;vy[2]=B+1; }
        if(!(inhex(vx[0],vy[0])&&inhex(vx[1],vy[1])&&inhex(vx[2],vy[2]))) continue;
        cellv[nc]=0; for(int j=0;j<3;j++) cellv[nc]|=1u<<vid[vx[j]+n][vy[j]+n];
        cen[nc].x=3*A+1+t; cen[nc].y=3*B+1+t; nc++;
    }
    printf("hex(%d): %d cells, %d lattice points\n",n,nc,nv);
    long convex=0; uint64_t *hashes=malloc(sizeof(uint64_t)*100000); long nh=0;
    for(uint32_t mask=1; mask<(1u<<nc); mask++){
        uint32_t vm=0; int cnt=0;
        for(uint32_t m=mask;m;m&=m-1){ int c=__builtin_ctz(m); vm|=cellv[c]; cnt++; }
        /* monotone chain on the present vertices (already sorted) */
        Pt h[128]; int k=0;
        for(int i=0;i<nv;i++) if(vm>>i&1){ while(k>=2 && cross(h[k-2],h[k-1],verts[i])<=0) k--; h[k++]=verts[i]; }
        int lo=k+1;
        for(int i=nv-2;i>=0;i--) if(vm>>i&1){ while(k>=lo && cross(h[k-2],h[k-1],verts[i])<=0) k--; h[k++]=verts[i]; }
        k--;
        long a2=0; for(int i=0;i<k;i++){ Pt p=h[i],q=h[(i+1)%k]; a2+=(long)p.x*q.y-(long)q.x*p.y; }
        if(a2<0) a2=-a2;
        if(a2!=cnt) continue;        /* hull area (in half-parallelograms) = number of cells */
        convex++;
        /* canonical form of the cell set */
        Pt base[64],tr[64],best[64]; int kk=0, have=0;
        for(uint32_t m=mask;m;m&=m-1){ base[kk++]=cen[__builtin_ctz(m)]; }
        for(int g=0;g<12;g++){
            for(int i=0;i<kk;i++){ int x=base[i].x,y=base[i].y; if(g>=6){int t=x;x=y;y=t;} for(int r=0;r<g%6;r++){int nx=-y,ny=x+y;x=nx;y=ny;} tr[i].x=x; tr[i].y=y; }
            qsort(tr,kk,sizeof(Pt),cmp_pt);
            int dx=3*floordiv3(tr[0].x), dy=3*floordiv3(tr[0].y);
            for(int i=0;i<kk;i++){ tr[i].x-=dx; tr[i].y-=dy; }
            int better=!have; if(have){ for(int i=0;i<kk;i++){ int c=cmp_pt(&tr[i],&best[i]); if(c<0){better=1;break;} if(c>0)break; } }
            if(better){ memcpy(best,tr,kk*sizeof(Pt)); have=1; }
        }
        uint64_t hh=1469598103934665603ULL^(uint64_t)kk;
        for(int i=0;i<kk;i++){ hh=(hh^(uint64_t)(uint32_t)best[i].x)*1099511628211ULL; hh=(hh^(uint64_t)(uint32_t)best[i].y)*1099511628211ULL; hh^=hh>>29; }
        hashes[nh++]=hh;
    }
    int cmpu(const void*a,const void*b);
    /* distinct hashes */
    for(long i=1;i<nh;i++){ uint64_t v=hashes[i]; long j=i-1; while(j>=0&&hashes[j]>v){hashes[j+1]=hashes[j];j--;} hashes[j+1]=v; }
    long d=0; for(long i=0;i<nh;i++) if(i==0||hashes[i]!=hashes[i-1]) d++;
    printf("hex(%d): %ld non-empty subsets of cells whose union is convex (the hexagon included), in %ld congruence classes\n",n,convex,d);
    return 0;
}
