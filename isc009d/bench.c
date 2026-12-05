/* Research-only comparative fault-tolerance benchmark. */
#include "_base.generated.h"
#define DOTBOUND (2*BOUND)
static int32_t combined[CASES][3][D];
struct fault_delta { int n,j[2],v[2]; };
static struct fault_delta deltas[CASES][3];
static int dotrange(const int32_t*c){
    unsigned bad=0; for(int i=0;i<D;i++) bad|=(c[i]<-DOTBOUND||c[i]>DOTBOUND); return !bad;
}
static int dotcheck(const struct dot_case*t,const int32_t*c,const uint64_t*r){
    if(!dotrange(c))return 0;
    __m512i pw[9];prep(r,pw);
    __m512i u=mul31(eval8(t->a[0],N,pw),eval8(t->b[0],N,pw));
    __m512i v=mul31(eval8(t->a[1],N,pw),eval8(t->b[1],N,pw));
    return _mm512_cmpeq_epi64_mask(red(_mm512_add_epi64(u,v)),eval8(c,D,pw))==255;
}
static int dotrepair(const struct dot_case*t,int32_t*c){
    int64_t d0=0,d1=0,c0,c1;
    for(int k=0;k<2;k++){int64_t a0,a1,b0,b1;moments(t->a[k],N,&a0,&a1);moments(t->b[k],N,&b0,&b1);d0+=a0*b0;d1+=a1*b0+a0*b1;}
    moments(c,D,&c0,&c1);d0-=c0;d1-=c1;
    if(!d0||d0>8||d0< -8||d1%d0)return 0;
    int64_t j=d1/d0;if(j<0||j>=D)return 0;c[j]+=(int)d0;return 1;
}
__attribute__((noinline)) static int combined_dot(int i,int cache,int f,int live,int*out){
    const struct dot_case*t=&cases[i];const int32_t*c=combined[i][f];
    uint64_t p[8];const uint64_t*r=t->points[0];
    if(live){points8(p);r=p;}
    if(dotcheck(t,c,r)){fold(c,out);return 0;}
    if(dotrange(c)){int32_t tmp[D];memcpy(tmp,c,sizeof tmp);
        if(dotrepair(t,tmp)){if(live){points8(p);r=p;}else r=t->points[0]+8;
            if(dotcheck(t,tmp,r)){fold(tmp,out);return 1;}}}
    native_dot(t,cache,out);return 2;
}
static void inject(int*out,const struct fault_delta*d){
    for(int j=0;j<d->n;j++)out[d->j[j]]=modq(out[d->j[j]]+d->v[j]);
}
static int equal_poly(const int*a,const int*b){
    unsigned diff=0;for(int j=0;j<N;j++)diff|=(unsigned)(a[j]^b[j]);return diff==0;
}
/* Primary fault model: at most one of the native replicas' completed
   output vectors is corrupted; compare/adjudicate and inputs are trusted.
   common=1 is an explicitly out-of-model diagnostic. */
__attribute__((noinline)) static int redundant(int i,int cache,int f,int triple,int common,int*out){
    const struct dot_case*t=&cases[i];const struct fault_delta*d=&deltas[i][f];
    int x[N],y[N],z[N];int victim=i%(triple?3:2);
    native_dot(t,cache,x);native_dot(t,cache,y);
    if(common||victim==0)inject(x,d);
    if(common||victim==1)inject(y,d);
    if(!triple){if(equal_poly(x,y)){memcpy(out,x,sizeof x);return 0;}
        native_dot(t,cache,out);return 2;}
    native_dot(t,cache,z);if(!common&&victim==2)inject(z,d);
    if(equal_poly(x,y)||equal_poly(x,z))memcpy(out,x,sizeof x);
    else if(equal_poly(y,z))memcpy(out,y,sizeof y);
    else abort(); /* fail closed: no majority */
    return (equal_poly(x,y)&&equal_poly(y,z))?0:2;
}
static void prep_combined(void){
    for(int i=0;i<CASES;i++)for(int f=0;f<3;f++){
        for(int j=0;j<D;j++)combined[i][f][j]=cases[i].candidate[f][0][j]+cases[i].candidate[f][1][j];
        int y[N];fold(combined[i][f],y);struct fault_delta*d=&deltas[i][f];
        for(int j=0;j<N;j++)if(y[j]!=cases[i].expected[j]){
            assert(d->n<2);d->j[d->n]=j;d->v[d->n]=y[j]-cases[i].expected[j];d->n++;
        }
    }
}
static const char*methodnames[]={"native","dmr","tmr","component_live","combined_live","combined_pregen"};
static int execute(int m,int i,int cache,int f,int*out){
    if(m==0){native_dot(&cases[i],cache,out);return 0;}
    if(m<=2)return redundant(i,cache,f,m==2,0,out);
    if(m==3)return hybrid_dot(&cases[i],cache,f,1,out);
    return combined_dot(i,cache,f,m==4,out);
}
int main(void){
    __builtin_cpu_init();if(!__builtin_cpu_supports("avx2")||!__builtin_cpu_supports("avx512f")||!__builtin_cpu_supports("avx512dq"))return 2;
    init_cases();prep_combined();
    int common_wrong[2]={0,0},common_changed=0,validation=0;
    for(int i=0;i<CASES;i++)for(int f=0;f<3;f++)for(int cache=0;cache<2;cache++){
        int out[N];for(int m=0;m<6;m++){execute(m,i,cache,f,out);assert(equal_poly(out,cases[i].expected));validation++;}
        if(f&&cache){if(deltas[i][f].n)common_changed++;
            for(int m=0;m<2;m++){redundant(i,cache,f,m,1,out);common_wrong[m]+=!equal_poly(out,cases[i].expected);}
        }
    }
    fprintf(stderr,"Validated %d method/case/cache/fault combinations; common-mode diagnostic: changed=%d, DMR wrong=%d, TMR wrong=%d.\n",validation,common_changed,common_wrong[0],common_wrong[1]);
    puts("method,cache,mixed,batch,operations,elapsed_ns,path0,path1,path2");
    for(int batch=0;batch<21;batch++)for(int it=0;it<24;it++){
        int mode=(it+batch)%24,m=mode%6,cache=(mode/6)%2,mix=mode/12;
        int count[3]={0};uint64_t acc=0,start=now();
        for(int rep=0;rep<4;rep++)for(int i=0;i<CASES;i++){
            int out[N],bucket=(i+rep+batch)%10,f=mix?(bucket<6?0:bucket<9?1:2):0;
            int s=execute(m,i,cache,f,out);count[s]++;acc+=out[(i+rep)%N];
        }
        uint64_t dt=now()-start;sink^=acc;
        printf("%s,%d,%d,%d,%d,%llu,%d,%d,%d\n",methodnames[m],cache,mix,batch,4*CASES,(unsigned long long)dt,count[0],count[1],count[2]);
    }
    fprintf(stderr,"sink=%llu\n",(unsigned long long)sink);return 0;
}
