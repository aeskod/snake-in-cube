/* Exhaustive induced-path test in P6 x P6 x P6. See PROOF.md.
   The default target is 115 vertices. Use 114 as a positive control.
   Local bit x + 3*y + 9*z increases inward from each outer corner. */
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "weights.h"

_Static_assert(CHAR_BIT == 8 && sizeof(int) == 4 && sizeof(size_t) >= 8,
               "Requires 32-bit int and 64-bit size_t");
typedef unsigned U;
typedef long long I;
typedef unsigned short H;
typedef unsigned char Byte;
#define each(i,x) for(U i=(x);i;i&=i-1)
#define MAXF 12000
#define INF 200000000
enum { B=146057865, S=10000000, E=2432391, W=7500000 };

static void die(const char *message){
    fprintf(stderr,"ERROR: %s\n",message);
    exit(EXIT_FAILURE);
}
static void *allocate(size_t bytes){
    void *p=malloc(bytes);
    if(!p)die("allocation failed");
    return p;
}
static int pop(U bits){
    int n=0;
    each(t,bits)n++;
    return n;
}
/* All callers pass a nonzero word. */
static int low(U bits){
    int n=0;
    while(!(bits&1)){bits>>=1;n++;}
    return n;
}
static U extract(U bits,U mask){
    U result=0,index=1;
    each(t,mask){
        if(bits & (t & -t))result|=index;
        index<<=1;
    }
    return result;
}

typedef struct { U mask; int cost; H f[3]; Byte k,e; } Block;
static Block *pool;
static int limit,target,lo,n,cap,numf;
static U adj[27],axes[27],facemask[3],bit[27][3],nbr[9];
static int fid[1<<18],weight[MAXF],label[MAXF];
static U need[27],A[3],C[3],occupied;
static int w[1<<18];
static I checks,roots;
static int fetch(int key){
    int i=fid[key];
    if(!i){
        if(numf+1>=MAXF)die("too many face labels");
        i=fid[key]=++numf;
        label[i]=key;
        weight[i]=w[key];
    }
    return i;
}
static void record(int k,int e){
    int a=512*A[0]+C[0],b=512*A[1]+C[1],c=512*A[2]+C[2];
    int cost=B-k*S+e*E-w[a]-w[b]-w[c];
    checks++;
    if(cost<0)die("negative block cost");
    if(cost>limit)return;
    if(n>=cap)die("block capacity exceeded");
    int x=fetch(a),y=fetch(b),z=fetch(c);
    pool[n++]=(Block){occupied,cost,{x,y,z},k,e};
    if(cost<=limit/8)roots++;
}
/* For an occupied vertex needing d edges choose d or d-1 outward
   crossings. The latter choice makes it an endpoint. */
static void attach(U free,int k,int e){
    if(!free){record(k,e);return;}
    int i=low(free);
    U possible=axes[i];
    for(U t=possible;;t=(t-1)&possible){
        int d=need[i]-pop(t);
        if(d>=0&&d<=1&&e+d<=2){
            each(r,t){
                int a=low(r);
                if(C[a]&nbr[low(bit[i][a])])goto skip;
            }
            each(r,t){int a=low(r); C[a]|=bit[i][a];}
            attach(free&(free-1),k,e+d);
            each(r,t){int a=low(r); C[a]^=bit[i][a];}
        }
        skip: if(!t)break;
    }
}
static void finish(U m,int k,U two){
    U border=0;
    int e=0;
    each(t,m&~two){
        int i=low(t);
        int d=2-pop(adj[i]&m);
        if(!axes[i]){if(d>1||(e+=d)>2)return;}
        else{need[i]=d;border|=1u<<i;}
    }
    /* An unvisited component after this flood would be a cycle. */
    U seen=m&~two,more=seen;
    while(more){
        U next=adj[low(more)]&m&~seen;
        seen|=next;more=(more&(more-1))|next;
    }
    if(seen!=m)return;
    for(int j=0;j<3;j++)A[j]=extract(m,facemask[j]);
    occupied=m;
    attach(border,k,e);
}
/* one and two mark sites with at least one or two selected neighbors. */
static void grow(int i,U m,int k,U one,U two){
    if(k+27-i<lo)return;
    if(i==27){finish(m,k,two);return;}
    grow(i+1,m,k,one,two);
    U j=adj[i]&m;
    if((j&two)||pop(j)>2)return;
    grow(i+1,m|(1u<<i),k+1,one|adj[i],two|(one&adj[i]));
}
static void generate(void){
    for(int i=0;i<27;i++)for(int j=0,h=1;j<3;j++,h*=3){
        if(i/h%3==2){
            axes[i]|=1u<<j;
            bit[i][j]=1u<<pop(facemask[j]);
            facemask[j]|=1u<<i;
        }else adj[i]|=1u<<(i+h);
        if(i/h%3)adj[i]|=1u<<(i-h);
    }
    for(int i=0;i<9;i++)nbr[i]=adj[i]&511;
    grow(0,0,0,0,0);
}
typedef struct { int count; int *ptr; } List;
typedef struct { int id,cost; } Entry;
typedef struct { int count; Entry *ptr; } Entries;
static List ix[3][3][MAXF];
static List pair[3][3][512*512];
static H comp[MAXF][512],ncomp[MAXF];
static Entries first[2][3][MAXF];
static int least[MAXF][3];
static int cmp(const void *x,const void *y){
    return ((const Block *)x)->cost-((const Block *)y)->cost;
}
static int cmpentry(const void *x,const void *y){
    return ((const Entry *)x)->cost-((const Entry *)y)->cost;
}
static int match(int a,int b){
    U u=label[a],v=label[b];
    return !((u^v)&511) && ((u&v)>>9)==(u&511);
}
static int cross(int a,int b){return 512*(label[a]&511)+(label[b]&511);}
static int crossindex(int d,Block *p){
    return cross(p->f[(d+1)%3],p->f[(d+2)%3]);
}
static int min(int a,int b){return a<b?a:b;}
static int max(int a,int b){return a>b?a:b;}

/* ix is keyed by full label, pair by two crossing masks. Both are
   sorted by block cost. first includes the incoming edge cost too. */
static void prep(void){
    int *mem=allocate(6ULL*n*sizeof(int));
    for(int a=1;a<=numf;a++){
        for(int b=1;b<=numf;b++)if(match(a,b)){
            if(ncomp[a]>=512)die("face compatibility overflow");
            comp[a][ncomp[a]++]=b;
        }
        for(int j=0;j<3;j++)least[a][j]=INF;
    }
    qsort(pool,n,sizeof(Block),cmp);
    for(int i=0;i<n;i++){
        Block *p=pool+i;
        for(int d=0;d<3;d++){
            ix[d][p->e][p->f[d]].count++;
            pair[d][p->e][crossindex(d,p)].count++;
        }
    }
    I cnt=0;
    for(int d=0;d<3;d++)for(int e=0;e<3;e++){
        for(int a=1;a<=numf;a++){
            List *v=&ix[d][e][a];v->ptr=mem+cnt;cnt+=v->count;v->count=0;
        }
        for(int a=0;a<512*512;a++){
            List *v=&pair[d][e][a];v->ptr=mem+cnt;cnt+=v->count;v->count=0;
        }
    }
    if(cnt!=6LL*n)die("incorrect index size");
    for(int i=0;i<n;i++){
        Block *p=pool+i;
        for(int d=0;d<3;d++){
            List *v=&ix[d][p->e][p->f[d]];v->ptr[v->count++]=i;
            v=&pair[d][p->e][crossindex(d,p)];v->ptr[v->count++]=i;
        }
    }
    for(int e=0;e<3;e++)for(int a=1;a<=numf;a++){
        int best=INF;
        for(int j=0;j<ncomp[a];j++){
            int b=comp[a][j],shift=weight[a]+weight[b];
            List v=ix[0][e][b];
            if(v.count)best=min(best,pool[*v.ptr].cost+shift);
        }
        least[a][e]=best;
    }
    for(int d=0;d<2;d++)for(int e=0;e<3;e++)for(int a=1;a<=numf;a++){
        Entries *z=&first[d][e][a];
        int capacity=0;
        for(int j=0;j<ncomp[a];j++){
            int b=comp[a][j],shift=weight[a]+weight[b];
            List v=ix[d][e][b];
            for(int k=0;k<v.count;k++){
                if(pool[v.ptr[k]].cost+shift>limit/(d?2:4))break;
                capacity++;
            }
        }
        if(!capacity)continue;
        z->ptr=allocate(sizeof(Entry)*capacity);
        for(int j=0;j<ncomp[a];j++){
            int b=comp[a][j],shift=weight[a]+weight[b];
            List v=ix[d][e][b];
            for(int k=0;k<v.count;k++){
                int id=v.ptr[k],co=pool[id].cost+shift;
                if(co>limit/(d?2:4))break;
                if(z->count>=capacity)die("entry capacity exceeded");
                z->ptr[z->count++]=(Entry){id,co};
            }
        }
        if(z->count!=capacity)die("incomplete index");
        qsort(z->ptr,z->count,sizeof(Entry),cmpentry);
    }
}
static int two(int a,int b,int e){
    int best=INF;
    for(int j=0;j<=e;j++)best=min(best,least[a][j]+least[b][e-j]);
    return best;
}
static int four(int a,int b,int c,int d,int e){
    int best=INF;
    for(int j=0;j<=e;j++)best=min(best,two(a,b,j)+two(c,d,e-j));
    return best;
}

static void back(I *,Block *,Block *,Block *,Block *,int,int);
static void close_front(I *vis,Block *p,Block *q,Block *r,int cost,int left){
    int a=r->f[0], b=q->f[1], j=cross(a,b);
    for(int e=0;e<=left;e++){
        List w=pair[2][e][j];
        for(int i=0;i<w.count;i++){
            Block *s=pool+w.ptr[i];
            if(s->cost+cost>limit/2)break;
            vis[4]++;
            int x=s->f[0],y=s->f[1];
            if(!match(a,x)||!match(b,y))continue;
            int co=cost+s->cost+weight[x]+weight[a]+weight[y]+weight[b];
            if(co>limit/2)continue;
            vis[5]++;
            if(co+four(p->f[2],q->f[2],r->f[2],s->f[2],left-e)>limit)continue;
            vis[6]++;
            back(vis,p,q,r,s,limit-co,left-e);
        }
    }
}
/* Choose the cheaper extension of the row. The other orientation
   is also explored by search. Nonnegative edge costs pay for the rest. */
static void third(I *vis,Block *p,Block *q,int cost,int left){
    int a=p->f[1],b=q->f[1];
    for(int e=0;e<=left;e++){
        Entries l=first[1][e][a];
        int mincost=INF;
        for(int j=0;j<=left-e;j++)mincost=min(mincost,least[b][j]);
        int cap=min((limit/2-cost)/2,limit/2-cost-mincost);
        for(int i=0;i<l.count;i++){
            int co=l.ptr[i].cost;
            if(co>cap)break;
            vis[3]++;
            close_front(vis,p,q,pool+l.ptr[i].id,cost+co,left-e);
        }
    }
}
static void search(I *vis){
    for(int i=0;i<n;i++){
        Block *p=pool+i;
        if(p->cost>limit/8)break;
        vis[1]++;
        for(int e=0;e<=2-p->e;e++){
            Entries z=first[0][e][p->f[0]];
            for(int j=0;j<z.count;j++){
                int cost=p->cost+z.ptr[j].cost;
                if(cost>limit/4)break;
                Block *q=pool+z.ptr[j].id;
                if(q->cost<p->cost)continue;
                vis[2]++;
                third(vis,p,q,cost,2-p->e-e);
                third(vis,q,p,cost,2-p->e-e);
            }
        }
    }
}
static int nf, *mat[3],zcount[MAXF][3],tp[MAXF];
static int transpose(int m){
    int r=0;
    each(t,m){int j=low(t);r|=1<<(j%3*3+j/3);}
    return r;
}
/* mat[e][a,b] is the least total cost of a block with e endpoints
   and two incoming edges from labels a,b in directions Y and Z.
   First minimize over the Y face, then over Z. */
static void prepare_pairs(void){
    nf=numf+1;
    int sz=nf*nf;
    int *mem=allocate(4ULL*sz*sizeof(int));
    for(int a=1;a<nf;a++){
        int key=label[a];
        tp[a]=fid[transpose(key>>9)*512+transpose(key&511)];
        if(!tp[a]||weight[tp[a]]!=weight[a])die("missing or asymmetric transpose");
        int count=0;
        for(int e=0;e<3;e++){
            for(int j=0;j<ncomp[a];j++)count+=ix[2][e][comp[a][j]].count;
            zcount[a][e]=count;
        }
    }
    int *tmp=mem+3*sz;
    for(int e=0;e<3;e++){
        mat[e]=mem+e*sz;
        int *out=mat[e];
        for(int i=0;i<sz;i++)out[i]=tmp[i]=INF;
        for(int i=0;i<n;i++)if(pool[i].e==e){
            Block *p=pool+i;
            int a=p->f[1], b=p->f[2];
            out[a*nf+b]=min(out[a*nf+b],p->cost+weight[a]+weight[b]);
        }
        for(int a=1;a<nf;a++)for(int j=0;j<ncomp[a];j++){
            int f=comp[a][j];
            for(int b=1;b<nf;b++)tmp[a*nf+b]=min(tmp[a*nf+b],out[f*nf+b]);
        }
        for(int a=1;a<nf;a++)for(int b=1;b<nf;b++){
            int m=INF;
            for(int j=0;j<ncomp[b];j++)m=min(m,tmp[a*nf+comp[b][j]]);
            out[a*nf+b]=m+weight[a]+weight[b];
        }
    }
}
/* Renaming X,Y exchanges the coordinates on the Z face only.
   For incoming X,Y use (X,Y,Z) -> (Y,Z,X), transposing both faces. */
static int key_z(int d,int h,int z){return nf*h+(d?z:tp[z]);}
static int key_xy(int x,int y){return tp[x]*nf+tp[y];}
static int join(int a,int b,int e){
    int best=INF;
    for(int j=0;j<=e;j++)best=min(best,mat[j][a]+mat[e-j][b]);
    return best;
}
static int lower3(int a,int b,int z,int e){
    int best=INF;
    for(int j=0;j<=e;j++)best=min(best,join(a,b,e-j)+least[z][j]);
    return best;
}
static int lower2(int a,int z,int e){
    int best=INF;
    for(int j=0;j<=e;j++)best=min(best,mat[j][a]+least[z][e-j]);
    return best;
}
static int exactxy(int a,int b,int z,int e){
    return max(mat[e][key_xy(a,b)],max(mat[e][key_z(0,a,z)],mat[e][key_z(1,b,z)]));
}
static int witness[216];
static int connected(Block **p,I *v){
    Byte in[216]={0};
    int first=0;
    for(int j=0;j<8;j++)each(q,p[j]->mask){
        int i=low(q);
        int x=i%3,y=i/3%3,z=i/9;
        if(j&1)x=5-x;
        if(j&2)y=5-y;
        if(j&4)z=5-z;
        int id=36*x+6*y+z;in[id]=1;
        first=id;
    }
    int que[216];que[0]=first;in[first]=0;
    int n=1;
    for(int j=0;j<n;j++){
        int i=que[j];
        for(int h=1;h<=36;h*=6)for(int t=-1;t<=1;t+=2){
            int k=i+t*h;
            if((t==1?i/h%6<5:i/h%6>0)&&in[k]){que[n++]=k;in[k]=0;}
        }
    }
    if(n!=target)return 0;
    v[15]++;
    for(int j=0;j<n;j++)witness[j]=que[j];
    return 1;
}
static inline List plist(int d,int a,int z,int e){
    return d?pair[0][e][cross(a,z)]:pair[1][e][cross(z,a)];
}
static void last(I *vis,Block **layout,int slot,int cost,int e,int k){
    int x=layout[slot^1]->f[0],y=layout[slot^2]->f[1],z=layout[slot^4]->f[2];
    if(exactxy(x,y,z,e)>cost)return;
    vis[12]++;
    List v=pair[2][e][cross(x,y)],w=plist(0,x,z,e),u=plist(1,y,z,e);
    if(w.count<v.count)v=w;
    if(u.count<v.count)v=u;
    for(int i=0;i<v.count;i++){
        Block *p=pool+v.ptr[i];
        if(p->cost>cost)break;
        if(p->k!=k||!match(p->f[0],x)||!match(p->f[1],y)||!match(p->f[2],z))continue;
        vis[13]++;
        layout[slot]=p;
        connected(layout,vis);
    }
}
static void second(I *vis,Block **layout,int slot,int cost,int left,int k,int z1,int z2,int z3,int key1,int key2){
    Block *x=layout[4+slot];
    int a=x->f[0],b=x->f[1];
    for(int e=0;e<=left;e++){
        if(cost<mat[e][key1]+lower2(key2,z3,left-e))continue;
        List l=plist(0,a,z1,e);
        int cap=cost-lower2(key2,z3,left-e);
        for(int i=0;i<l.count;i++){
            Block *y=pool+l.ptr[i];
            if(y->cost>cap)break;
            int m=y->f[0],n=y->f[2];
            if(!match(m,a)||!match(n,z1))continue;
            int co=y->cost+weight[m]+weight[a]+weight[n]+weight[z1];
            if(co>cap)continue;
            vis[9]++;
            layout[4+(slot^1)]=y;
            int key3=key_z(1,y->f[1],z3);
            for(int f=0;f<=left-e;f++){
                int g=left-e-f;
                int budget=cost-co-mat[g][key3];
                if(budget<mat[f][key2])continue;
                List t=plist(1,b,z2,f);
                for(int j=0;j<t.count;j++){
                    Block *z=pool+t.ptr[j];
                    if(z->cost>budget)break;
                    int h=z->f[1],l2=z->f[2];
                    if(!match(h,b)||!match(l2,z2))continue;
                    int c=z->cost+weight[h]+weight[b]+weight[l2]+weight[z2];
                    if(c>budget)continue;
                    vis[10]++;
                    layout[4+(slot^2)]=z;
                    last(vis,layout,4+(slot^3),cost-co-c,g,k-y->k-z->k);
                }
            }
        }
    }
}
/* Back layer. Assign an arbitrary first corner (fewest candidates),
   then its X and Y neighbors, finally the opposite corner.
   Bounds for disjoint remaining blocks omit edges between them. */
static void back(I *vis,Block *p,Block *q,Block *r,Block *s,int cost,int left){
    Block *t[8]={p,q,r,s};
    int slot=0;
    for(int i=1;i<4;i++)if(zcount[t[i]->f[2]][left]<zcount[t[slot]->f[2]][left])slot=i;
    int a=t[slot]->f[2],b=t[slot^1]->f[2],c=t[slot^2]->f[2],d=t[slot^3]->f[2];
    int k=target-p->k-q->k-r->k-s->k;
    for(int e=0;e<=left;e++){
        int rem=left-e,bound=INF;
        for(int j=0;j<=rem;j++)bound=min(bound,two(b,c,j)+least[d][rem-j]);
        int cap=cost-bound;
        if(cap<least[a][e])continue;
        for(int j=0;j<ncomp[a];j++){
            int h=comp[a][j],shift=weight[a]+weight[h];
            List v=ix[2][e][h];
            for(int i=0;i<v.count;i++){
                Block *x=pool+v.ptr[i];
                int co=x->cost+shift;
                if(co>cap)break;
                vis[7]++;
                int key1=key_z(0,x->f[0],b),key2=key_z(1,x->f[1],c);
                if(co+lower3(key1,key2,d,rem)>cost)continue;
                vis[8]++;
                t[slot+4]=x;
                second(vis,t,slot,cost-co,rem,k-x->k,b,c,d,key1,key2);
            }
        }
    }
}

static void check_weights(void){
    for(int i=0;i<(1<<18);i++)w[i]=W;
    for(size_t i=0;i<sizeof prices / sizeof prices[0];i++){
        int key=prices[i][0], value=prices[i][1];
        if(key<0 || key>=(1<<18) || value < -W || value>W ||
           ((key&511)&~(key>>9)))die("invalid weight");
        int other=512*transpose(key>>9)+transpose(key&511);
        w[key]=w[other]=value;
    }
    for(int a=0;a<512;a++)for(int b=0;b<512;b++){
        int key=512*a+(a&b);
        if(w[key]+w[512*b+(a&b)]<0)die("negative interface cost");
        if(w[key]!=w[512*transpose(a)+transpose(a&b)])die("asymmetric weight");
    }
}

/* Convert the last connected solution into an ordered path for the validator. */
static void print_path(void){
    Byte used[216]={0};
    int next[216][2],degree[216]={0},start=-1;
    for(int i=0;i<target;i++)used[witness[i]]=1;
    for(int i=0;i<216;i++)if(used[i]){
        for(int h=1;h<=36;h*=6)for(int d=-1;d<=1;d+=2){
            int v=i+d*h;
            if((d==1?i/h%6<5:i/h%6>0)&&used[v]){
                if(degree[i]==2)die("invalid solution degree");
                next[i][degree[i]++]=v;
            }
        }
        if(degree[i]==1)start=i;
    }
    putchar('[');
    int v=start;
    for(int i=0;i<target;i++){
        if(v<0||!used[v])die("invalid solution walk");
        printf("%s[%d,%d,%d]",i?",":"",v/36,v/6%6,v%6);
        used[v]=0;
        int u=-1;
        for(int j=0;j<degree[v];j++)if(used[next[v][j]])u=next[v][j];
        v=u;
    }
    puts("]");
}

int main(int argc,char **argv){
    if(argc>2 || (argc==2 && strcmp(argv[1],"115") && strcmp(argv[1],"114")))
        die("usage: snake [115|114]");
    target=argc==2 && !strcmp(argv[1],"114")?114:115;
    limit=8*B+2*E-target*S;
    lo=(B-3*W-limit+S-1)/S;
    check_weights();
    if(B-3*W-(lo-1)*S<=limit)die("invalid cutoff");
    cap=target==115?10000000:20000000;
    pool=allocate(sizeof(Block)*cap);
    generate();
    fprintf(stderr,"target=%d minimum=%d slack=%d checks=%lld patterns=%d labels=%d\n",
            target,lo,limit,checks,n,numf);
    prep();
    prepare_pairs();
    I visits[16]={0};
    search(visits);
    if(visits[1]!=roots || !roots)die("incomplete root coverage");
    fprintf(stderr,"roots=%lld fourth_candidates=%lld fronts=%lld compatible=%lld connected=%lld\n",
            visits[1],visits[4],visits[6],visits[13],visits[15]);
    if(visits[15]){
        print_path();
        fprintf(stderr,"FOUND %d vertices\n",target);
    }else{
        fprintf(stderr,"EXCLUDED %d vertices\n",target);
    }
    if((target==115 && visits[15]) || (target==114 && !visits[15]))
        die("unexpected outcome");
    return EXIT_SUCCESS;
}
