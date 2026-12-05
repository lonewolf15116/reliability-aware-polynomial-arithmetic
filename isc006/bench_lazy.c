#define _POSIX_C_SOURCE 200809L
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <assert.h>
#define N 256
#define D 511
#define Q 3329
#define P ((UINT64_C(1)<<61)-1)
#define CASES 256
#define BATCHES 21
#define REPS 16
static uint64_t state=123456789, sink;
static uint64_t rng(void){state^=state<<13;state^=state>>7;state^=state<<17;return state;}
static uint64_t rndp(void){uint64_t x;do{x=rng()&P;}while(x==P);return x;}
static uint64_t addp(uint64_t a,uint64_t b){uint64_t v=a+b;return v>=P?v-P:v;}
static uint64_t subp(uint64_t a,uint64_t b){return a>=b?a-b:P-(b-a);}
static uint64_t mulp(uint64_t a,uint64_t b){__uint128_t t=(__uint128_t)a*b;uint64_t z=(uint64_t)(t&P)+(uint64_t)(t>>61);return z>=P?z-P:z;}
static uint64_t signedp(int32_t x){return x<0?P-(uint64_t)(-(int64_t)x):(uint64_t)x;}
static uint64_t powp(uint64_t a,uint64_t k){uint64_t z=1;for(;k;k>>=1,a=mulp(a,a))if(k&1)z=mulp(z,a);return z;}
static uint64_t powers[D];
static int zetas[128],gammas[128];
static int modq(int x){int r=x%Q;return r<0?r+Q:r;}
static int powq(int a,int k){int z=1;for(;k;k>>=1,a=a*a%Q)if(k&1)z=z*a%Q;return z;}
static int rev7(int x){int r=0;for(int i=0;i<7;i++){r=2*r+(x&1);x>>=1;}return r;}
static void ntt(int *a){int k=1;for(int len=128;len>=2;len/=2)for(int start=0;start<N;start+=2*len){int z=zetas[k++];for(int j=start;j<start+len;j++){int t=z*a[j+len]%Q,u=a[j];a[j]=modq(u+t);a[j+len]=modq(u-t);}}}
static void intt(int *a){int k=127;for(int len=2;len<=128;len*=2)for(int start=0;start<N;start+=2*len){int z=zetas[k--];for(int j=start;j<start+len;j++){int u=a[j],v=a[j+len];a[j]=modq(u+v);a[j+len]=modq(z*(v-u));}}for(int j=0;j<N;j++)a[j]=a[j]*3303%Q;}
static void basemul(int *a,const int *b){for(int i=0;i<128;i++){int u=a[2*i],v=a[2*i+1],x=b[2*i],y=b[2*i+1];a[2*i]=(u*x+(v*y%Q)*gammas[i])%Q;a[2*i+1]=(u*y+v*x)%Q;}}
__attribute__((noinline)) static void digital(const int32_t *a,const int32_t *b,int *out,int cached,const int *cached_b){int aa[N],bb[N];for(int i=0;i<N;i++)aa[i]=modq(a[i]);ntt(aa);if(cached)memcpy(bb,cached_b,sizeof bb);else{for(int i=0;i<N;i++)bb[i]=modq(b[i]);ntt(bb);}basemul(aa,bb);intt(aa);memcpy(out,aa,sizeof aa);}
static uint64_t eval(const int32_t *a,int n,uint64_t r){uint64_t v=0;for(int j=n-1;j>=0;j--)v=addp(mulp(v,r),signedp(a[j]));return v;}
// Four interleaved Horner chains, recombined in original coefficient order.
static uint64_t eval4(const int32_t *a,int n,uint64_t r,uint64_t r4){uint64_t v0=0,v1=0,v2=0,v3=0;int j=(n+3)/4*4-4;if(j+3>=n){v0=signedp(a[j]);if(j+1<n)v1=signedp(a[j+1]);if(j+2<n)v2=signedp(a[j+2]);j-=4;}for(;j>=0;j-=4){v0=addp(mulp(v0,r4),signedp(a[j]));v1=addp(mulp(v1,r4),signedp(a[j+1]));v2=addp(mulp(v2,r4),signedp(a[j+2]));v3=addp(mulp(v3,r4),signedp(a[j+3]));}return addp(v0,mulp(r,addp(v1,mulp(r,addp(v2,mulp(r,v3))))));}
static uint64_t syndrome(const int32_t*a,const int32_t*b,const int32_t*c,uint64_t r,int block){if(!block)return subp(mulp(eval(a,N,r),eval(b,N,r)),eval(c,D,r));uint64_t r2=mulp(r,r),r4=mulp(r2,r2);return subp(mulp(eval4(a,N,r,r4),eval4(b,N,r,r4)),eval4(c,D,r,r4));}
static uint64_t sum(const int32_t *a,int n){int64_t v=0;for(int i=0;i<n;i++)v+=a[i];return v<0?P-(uint64_t)(-v):(uint64_t)v;}
static void fold(const int32_t*c,int*out){for(int j=0;j<N;j++)out[j]=modq(c[j]-(j+N<D?c[j+N]:0));}
// Return 0 accept, 1 repair, 2 fallback. Fresh independent points supplied after repair candidate fixed in real design.
__attribute__((noinline)) static int adaptive(const int32_t*a,const int32_t*b,const int32_t*y,int*out,int k,int block,const uint64_t *r){int32_t c[D];memcpy(c,y,sizeof c);uint64_t d0=subp(mulp(sum(a,N),sum(b,N)),sum(c,D)),d1=syndrome(a,b,c,3,block);int mode=0;if(d0||d1){if(!d0)goto fallback;int64_t e=d0<=P/2?(int64_t)d0:-(int64_t)(P-d0);if(e>8||e< -8)goto fallback;uint64_t ratio=mulp(d1,powp(d0,P-2));int j;for(j=0;j<D&&powers[j]!=ratio;j++);if(j==D)goto fallback;c[j]+=(int)e;mode=1;}for(int i=0;i<k;i++)if(syndrome(a,b,c,r[i],block))goto fallback;fold(c,out);return mode;fallback:return 2;}
// Check first; only evaluate fixed repair syndromes after an observed failure.
// For repaired candidates use a separate pre-generated random point set.
__attribute__((noinline)) static int lazy(const int32_t*a,const int32_t*b,const int32_t*y,int*out,int k,const uint64_t *r){for(int i=0;i<k;i++)if(syndrome(a,b,y,r[i],1))return adaptive(a,b,y,out,k,1,r+3);fold(y,out);return 0;}
struct item{int32_t a[N],b[N],c[D],y[3][D];int exact[N],cached[N];uint64_t r[6];};static struct item items[CASES];
static uint64_t now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC_RAW,&t);return (uint64_t)t.tv_sec*1000000000+t.tv_nsec;}
int main(void){for(int i=0;i<128;i++){zetas[i]=powq(17,rev7(i));gammas[i]=powq(17,2*rev7(i)+1);}for(int j=0;j<D;j++)powers[j]=powp(3,j);for(int i=0;i<CASES;i++){struct item*t=&items[i];for(int j=0;j<N;j++){t->a[j]=(int)(rng()%3329)-1664;int b=0;for(int l=0;l<3;l++)b+=(rng()&1);for(int l=0;l<3;l++)b-=(rng()&1);t->b[j]=b;t->cached[j]=modq(b);}ntt(t->cached);for(int j=0;j<N;j++)for(int l=0;l<N;l++)t->c[j+l]+=t->a[j]*t->b[l];fold(t->c,t->exact);for(int m=0;m<3;m++)memcpy(t->y[m],t->c,sizeof t->c);int j=rng()%D;t->y[1][j]++;t->y[2][j]++;t->y[2][(j+1+rng()%(D-1))%D]++;for(int l=0;l<6;l++)t->r[l]=rndp();int out[N];for(int m=0;m<3;m++)for(int k=1;k<=3;k+=2){int mode=lazy(t->a,t->b,t->y[m],out,k,t->r);assert(mode==m);if(m<2)assert(!memcmp(out,t->exact,sizeof out));}for(int m=0;m<2;m++){digital(t->a,t->b,out,m,t->cached);assert(!memcmp(out,t->exact,sizeof out));}for(int block=0;block<=1;block++)for(int m=0;m<3;m++){for(int l=0;l<3;l++)assert(syndrome(t->a,t->b,t->y[m],t->r[l],0)==syndrome(t->a,t->b,t->y[m],t->r[l],1));int mode=adaptive(t->a,t->b,t->y[m],out,3,block,t->r);assert(mode==m);if(m<2)assert(!memcmp(out,t->exact,sizeof out));}}
puts("mode,batch,ns_per_operation");for(int batch=0;batch<BATCHES;batch++){for(int iter=0;iter<20;iter++){int mode=(iter+batch)%20;uint64_t start=now(),acc=0;for(int rep=0;rep<REPS;rep++)for(int j=0;j<CASES;j++){struct item*t=&items[j];int out[N];if(mode<2){digital(t->a,t->b,out,mode,t->cached);acc+=out[(rep+j)%N];}else if(mode<14){int v=mode-2, block=v/6,k=(v%6)/3?3:1,m=v%3;int status=adaptive(t->a,t->b,t->y[m],out,k,block,t->r);acc+=status==2?2:out[(rep+j)%N];}else{int v=mode-14,k=v/3?3:1,m=v%3;int status=lazy(t->a,t->b,t->y[m],out,k,t->r);acc+=status==2?2:out[(rep+j)%N];}}uint64_t dt=now()-start;sink^=acc;printf("%d,%d,%.6f\n",mode,batch,(double)dt/(REPS*CASES));}}fprintf(stderr,"validated %d cases; sink=%llu\n",CASES,(unsigned long long)sink);}
