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
#include <immintrin.h>
#define P31 2147483647LL
#define BOUND (256*1664*3)
static inline __m512i red(__m512i x){const __m512i p=_mm512_set1_epi64(P31);x=_mm512_add_epi64(_mm512_and_si512(x,p),_mm512_srai_epi64(x,31));x=_mm512_add_epi64(_mm512_and_si512(x,p),_mm512_srai_epi64(x,31));return _mm512_mask_sub_epi64(x,_mm512_cmpge_epi64_mask(x,p),x,p);}
static inline __m512i mul31(__m512i a,__m512i b){return red(_mm512_mul_epu32(a,b));}
static inline __m512i eval8(const int32_t*a,int n,const __m512i *pw){__m512i v=_mm512_setzero_si512();for(int j=((n+7)/8)*8-8;j>=0;j-=8){__m512i s0=_mm512_setzero_si512(),s1=s0,s2=s0,s3=s0;
#define TERM(k,s) if(j+k<n)s=_mm512_add_epi64(s,_mm512_mul_epi32(_mm512_set1_epi64(a[j+k]),pw[k]));
TERM(0,s0) TERM(1,s1) TERM(2,s2) TERM(3,s3) TERM(4,s0) TERM(5,s1) TERM(6,s2) TERM(7,s3)
#undef TERM
v=red(_mm512_add_epi64(_mm512_mul_epu32(v,pw[8]),_mm512_add_epi64(_mm512_add_epi64(s0,s1),_mm512_add_epi64(s2,s3))));}return v;}
static int range(const int32_t*c){unsigned bad=0;for(int i=0;i<D;i++)bad|=(c[i]<-BOUND||c[i]>BOUND);return !bad;}
static void prep(const uint64_t*r,__m512i*pw){pw[0]=_mm512_set1_epi64(1);pw[1]=_mm512_loadu_si512(r);for(int i=2;i<=8;i++)pw[i]=mul31(pw[i-1],pw[1]);}
__attribute__((noinline)) static int check8(const int32_t*a,const int32_t*b,const int32_t*c,const uint64_t*r){if(!range(c))return 0;__m512i pw[9];prep(r,pw);return _mm512_cmpeq_epi64_mask(mul31(eval8(a,N,pw),eval8(b,N,pw)),eval8(c,D,pw))==255;}
static uint64_t eval31(const int32_t*a,int n,uint64_t r){int64_t v=0;for(int j=n-1;j>=0;j--){v=(v*(int64_t)r+a[j])%P31;if(v<0)v+=P31;}return v;}
__attribute__((noinline)) static int scalar8(const int32_t*a,const int32_t*b,const int32_t*c,const uint64_t*r){if(!range(c))return 0;for(int k=0;k<8;k++)if(eval31(a,N,r[k])*eval31(b,N,r[k])%P31!=eval31(c,D,r[k]))return 0;return 1;}
__attribute__((noinline)) static int check3(const int32_t*a,const int32_t*b,const int32_t*c,const uint64_t*r){if(!range(c))return 0;for(int k=0;k<3;k++)if(syndrome(a,b,c,r[k],1))return 0;return 1;}
static void moments(const int32_t*a,int n,int64_t *s,int64_t *m){int64_t u=0,v=0;for(int i=0;i<n;i++){u+=a[i];v+=(int64_t)i*a[i];}*s=u;*m=v;}
static int repair(const int32_t*a,const int32_t*b,int32_t*c){int64_t a0,a1,b0,b1,c0,c1;moments(a,N,&a0,&a1);moments(b,N,&b0,&b1);moments(c,D,&c0,&c1);int64_t d0=a0*b0-c0,d1=a1*b0+a0*b1-c1;if(!d0||d0>8||d0< -8||d1%d0)return 0;int64_t j=d1/d0;if(j<0||j>=D)return 0;c[j]+=(int)d0;return 1;}
__attribute__((noinline)) static int pipeline(const int32_t*a,const int32_t*b,const int32_t*c,int*out,const uint64_t*r,int mode){if(check8(a,b,c,r)){fold(c,out);return 0;}if(mode && range(c)){int32_t temp[D];memcpy(temp,c,sizeof temp);if(repair(a,b,temp)&&check8(a,b,temp,r+8)){fold(temp,out);return 1;}}return 2;}
struct item{int32_t a[N],b[N],c[D],y[3][D];int exact[N],cached[N];uint64_t r[16],r61[3];};static struct item items[CASES];
static uint64_t now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC_RAW,&t);return (uint64_t)t.tv_sec*1000000000+t.tv_nsec;}
int main(void){for(int i=0;i<128;i++){zetas[i]=powq(17,rev7(i));gammas[i]=powq(17,2*rev7(i)+1);}for(int j=0;j<D;j++)powers[j]=powp(3,j);for(int i=0;i<CASES;i++){struct item*t=&items[i];for(int j=0;j<N;j++){t->a[j]=(int)(rng()%3329)-1664;int b=0;for(int l=0;l<3;l++)b+=(rng()&1);for(int l=0;l<3;l++)b-=(rng()&1);t->b[j]=b;t->cached[j]=modq(b);}ntt(t->cached);for(int j=0;j<N;j++)for(int l=0;l<N;l++)t->c[j+l]+=t->a[j]*t->b[l];fold(t->c,t->exact);for(int m=0;m<3;m++)memcpy(t->y[m],t->c,sizeof t->c);int j=rng()%D;t->y[1][j]++;t->y[2][j]++;t->y[2][(j+1+rng()%(D-1))%D]++;for(int l=0;l<16;l++){uint64_t x;do{x=rng()&P31;}while(x==P31);t->r[l]=x;}for(int l=0;l<3;l++)t->r61[l]=rndp();int out[N];for(int m=0;m<3;m++){assert(check8(t->a,t->b,t->y[m],t->r)==(m==0));assert(scalar8(t->a,t->b,t->y[m],t->r)==(m==0));assert(check3(t->a,t->b,t->y[m],t->r61)==(m==0));int mode=pipeline(t->a,t->b,t->y[m],out,t->r,1);assert(mode==m);if(m<2)assert(!memcmp(out,t->exact,sizeof out));}for(int m=0;m<2;m++){digital(t->a,t->b,out,m,t->cached);assert(!memcmp(out,t->exact,sizeof out));}int32_t alias[D];memcpy(alias,t->c,sizeof alias);alias[0]=INT32_MAX;assert(!check8(t->a,t->b,alias,t->r));__m512i pw[9];prep(t->r,pw);for(int m=0;m<5;m++){const int32_t*v=m==0?t->a:m==1?t->b:t->y[m-2];int n=m<2?N:D;uint64_t lanes[8];_mm512_storeu_si512(lanes,eval8(v,n,pw));for(int k=0;k<8;k++)assert(lanes[k]==eval31(v,n,t->r[k]));}}
puts("mode,batch,ns_per_operation");for(int batch=0;batch<15;batch++)for(int iter=0;iter<10;iter++){int mode=(iter+batch)%10;uint64_t start=now(),acc=0;for(int rep=0;rep<8;rep++)for(int j=0;j<CASES;j++){struct item*t=&items[j];int out[N];if(mode<2){digital(t->a,t->b,out,mode,t->cached);acc+=out[(rep+j)%N];}else if(mode==2){acc+=check3(t->a,t->b,t->c,t->r61);}else if(mode==3){acc+=scalar8(t->a,t->b,t->c,t->r);}else if(mode==4){acc+=check8(t->a,t->b,t->c,t->r);}else{int m=mode<8?mode-5:mode-8;int status=pipeline(t->a,t->b,t->y[m],out,t->r,mode<8);if(status==2)digital(t->a,t->b,out,0,t->cached);acc+=out[(rep+j)%N]+status;}}uint64_t dt=now()-start;sink^=acc;printf("%d,%d,%.6f\n",mode,batch,(double)dt/(8*CASES));}fprintf(stderr,"validated %d cases; sink=%llu\n",CASES,(unsigned long long)sink);}
