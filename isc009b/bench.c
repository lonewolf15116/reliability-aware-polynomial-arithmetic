/* ISC-009B candidate harness. Research-only; no production security claim. */
#define _GNU_SOURCE
#include <sys/random.h>
#include <errno.h>
#include "src/poly_k.h"
#define main isc007_original_main
#include "../isc007/bench_moment.c"
#undef main
#if MLKEM_K != 2
#error Build with MLK_CONFIG_PARAMETER_SET=512
#endif
struct dot_case {
    int32_t a[2][N], b[2][N], candidate[3][2][D];
    int expected[N];
    mlk_polyvec cached;
    mlk_polyvec_mulcache cache;
    uint64_t points[2][16];
};
static struct dot_case cases[CASES];
static void load_vec(mlk_polyvec *v, const int32_t x[2][N]) {
    for(int k=0;k<2;k++) for(int i=0;i<N;i++) v->vec[k].coeffs[i]=(int16_t)x[k][i];
}
static void prep_cache(struct dot_case *t) {
    load_vec(&t->cached,t->b); mlk_polyvec_ntt(&t->cached);
    mlk_polyvec_mulcache_compute(&t->cache,&t->cached);
}
__attribute__((noinline)) static void native_dot(const struct dot_case *t,int cached,int out[N]) {
    mlk_polyvec a,b; mlk_polyvec_mulcache cache; mlk_poly c;
    const mlk_polyvec *bp=&t->cached; const mlk_polyvec_mulcache *cp=&t->cache;
    load_vec(&a,t->a); mlk_polyvec_ntt(&a); mlk_polyvec_reduce(&a);
    if(!cached){load_vec(&b,t->b);mlk_polyvec_ntt(&b);mlk_polyvec_mulcache_compute(&cache,&b);bp=&b;cp=&cache;}
    mlk_polyvec_basemul_acc_montgomery_cached(&c,&a,bp,cp);
    mlk_poly_invntt_tomont(&c);mlk_poly_reduce(&c);
    for(int i=0;i<N;i++)out[i]=modq(c.coeffs[i]);
}
int randombytes(uint8_t *out,size_t n){while(n){ssize_t z=getrandom(out,n,0);if(z<0&&errno==EINTR)continue;if(z<=0)return -1;out+=z;n-=(size_t)z;}return 0;}
static void points8(uint64_t *p){uint32_t u[8];if(randombytes((uint8_t*)u,sizeof u))abort();for(int i=0;i<8;i++){u[i]&=0x7fffffffU;while(u[i]==0x7fffffffU){if(randombytes((uint8_t*)&u[i],sizeof u[i]))abort();u[i]&=0x7fffffffU;}p[i]=u[i];}}
static int verify_live(const int32_t *a,const int32_t *b,const int32_t *c){uint64_t p[8];points8(p);return check8(a,b,c,p);}
static int component(const struct dot_case*t,int k,int fault,int live,int out[N]){
    const int32_t *a=t->a[k],*b=t->b[k],*c=t->candidate[fault][k];
    if(!live)return pipeline(a,b,c,out,t->points[k],1);
    if(verify_live(a,b,c)){fold(c,out);return 0;}
    if(range(c)){int32_t tmp[D];memcpy(tmp,c,sizeof tmp);if(repair(a,b,tmp)&&verify_live(a,b,tmp)){fold(tmp,out);return 1;}}
    return 2;
}
/* Candidate generation intentionally excluded: optimistic lower bound on hybrid cost. */
__attribute__((noinline)) static int hybrid_dot(const struct dot_case*t,int cached,int fault,int live,int out[N]){
    int x[N],y[N],s0=component(t,0,fault,live,x);if(s0==2){native_dot(t,cached,out);return 2;}
    int s1=component(t,1,fault,live,y);if(s1==2){native_dot(t,cached,out);return 2;}
    for(int i=0;i<N;i++)out[i]=modq(x[i]+y[i]);return s0||s1;
}
static void init_cases(void){
    for(int i=0;i<CASES;i++){
        struct dot_case*t=&cases[i];int expected[2][N];
        for(int k=0;k<2;k++){
            for(int j=0;j<N;j++){int a=(int)(rng()%Q)-1664,b=0;for(int l=0;l<3;l++)b+=(int)(rng()&1);for(int l=0;l<3;l++)b-=(int)(rng()&1);if(i<4){a=((i&1)&&j%2)?-1664:1664;b=((i&2)&&j%2)?-3:3;}t->a[k][j]=a;t->b[k][j]=b;}
            for(int j=0;j<N;j++)for(int l=0;l<N;l++)t->candidate[0][k][j+l]+=t->a[k][j]*t->b[k][l];
            fold(t->candidate[0][k],expected[k]);
            for(int f=1;f<3;f++)memcpy(t->candidate[f][k],t->candidate[0][k],sizeof t->candidate[0][k]);
            /* single error in one component, then two cancelling errors in same component. */
            if(k==i%2){int j=rng()%D,h=(j+1+rng()%(D-1))%D;t->candidate[1][k][j]+=1;t->candidate[2][k][j]+=1;t->candidate[2][k][h]-=1;}
            points8(t->points[k]);points8(t->points[k]+8);
        }
        for(int j=0;j<N;j++)t->expected[j]=modq(expected[0][j]+expected[1][j]);prep_cache(t);
        int out[N];for(int cached=0;cached<2;cached++){native_dot(t,cached,out);assert(!memcmp(out,t->expected,sizeof out));for(int live=0;live<2;live++)for(int f=0;f<3;f++){int s=hybrid_dot(t,cached,f,live,out);assert(s==f|| (f==1&&s==2));assert(!memcmp(out,t->expected,sizeof out));}}
    }
}
static const char *names[]={"native_full","native_cached","hybrid_clean_full_pregen","hybrid_clean_cached_pregen","hybrid_mixed_full_pregen","hybrid_mixed_cached_pregen","hybrid_clean_full_live","hybrid_clean_cached_live","hybrid_mixed_full_live","hybrid_mixed_cached_live"};
int main(void){
    __builtin_cpu_init();if(!__builtin_cpu_supports("avx2")||!__builtin_cpu_supports("avx512f")||!__builtin_cpu_supports("avx512dq")){fprintf(stderr,"Required CPU feature missing\n");return 2;}
    init_cases();fprintf(stderr,"Validated %d cases against exact schoolbook oracle in every path.\n",CASES);
    puts("mode,batch,operations,elapsed_ns,accept,repair,fallback");
    for(int batch=0;batch<21;batch++)for(int iter=0;iter<10;iter++){
        int mode=(iter+batch)%10;uint64_t acc=0;int count[3]={0};uint64_t start=now();
        for(int rep=0;rep<4;rep++)for(int i=0;i<CASES;i++){int out[N],s=0;const struct dot_case*t=&cases[i];if(mode<2)native_dot(t,mode%2,out);else{int mix=(mode==4||mode==5||mode==8||mode==9);int bucket=(i+rep+batch)%10;int fault=mix?(bucket<6?0:bucket<9?1:2):0;s=hybrid_dot(t,mode%2,fault,mode>=6,out);count[s]++;}acc+=out[(i+rep)%N];}
        uint64_t dt=now()-start;sink^=acc;printf("%s,%d,%d,%llu,%d,%d,%d\n",names[mode],batch,4*CASES,(unsigned long long)dt,count[0],count[1],count[2]);
    }
    fprintf(stderr,"sink=%llu\n",(unsigned long long)sink);return 0;
}
