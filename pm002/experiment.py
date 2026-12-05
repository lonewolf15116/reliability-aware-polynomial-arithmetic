import numpy as np, math, json, time
from pathlib import Path
from sklearn.metrics import roc_auc_score
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
NMAX=20000
sieve=np.ones(NMAX+1,dtype=bool); sieve[:2]=False
for p in range(2,math.isqrt(NMAX)+1):
    if sieve[p]: sieve[p*p::p]=False
small=[2,3,5,7,11,13,17,19,23,29,31]
# All odd n up to 5001, plus all hard candidates above 5001.
ns=[n for n in range(3,NMAX+1,2) if n<=5001 or all(n%p for p in small)]
K=32
maxerr=0.; fullcorrect=0; fixedcorrect=0; hard=[]; records=[]; maxgcd_phase_err=0.
def jacobi(a,n):
    a%=n; s=1
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5): s=-s
        a,n=n,a
        if a%4==n%4==3: s=-s
        a%=n
    return s if n==1 else 0

def morph_features(z):
    # identical deterministic nonlinear polar mapping for all numbers
    theta=2*np.pi*np.arange(len(z))/len(z)
    a=np.angle(z); r=1+.3*np.cos(a+3*theta)+.2*np.sin(2*a-5*theta)
    w=r*np.exp(1j*(theta+.35*np.sin(a+theta)))
    diff=np.abs(np.roll(w,-1)-w); f=np.abs(np.fft.fft(w))**2; f/=f.sum()
    return [r.mean(),r.std(),diff.mean(),diff.std(),diff.max(),-np.sum(f*np.log(f+1e-30)),*f[:9]]
start=time.perf_counter()
for n in ns:
    j=np.arange(n,dtype=np.int64)
    h=np.bincount((j*j)%n,minlength=n)
    z=np.fft.ifft(h)*np.sqrt(n)
    g=np.gcd(n,np.arange(1,n,dtype=np.int64))
    err=float(np.max(np.abs(np.abs(z[1:])**2-g)))
    maxerr=max(maxerr,err)
    pred=bool(np.max(np.abs(z[1:])**2)<1.5)
    fullcorrect+=pred==bool(sieve[n])
    k=np.arange(1,min(K,n-1)+1)
    limited=bool(np.max(np.abs(z[k])**2)<1.5)
    fixedcorrect+=limited==bool(sieve[n])
    if n>31*31 and all(n%p for p in small):
        # 32 probes; no factor can be seen in these probes. Phase retains Jacobi data.
        js=np.array([jacobi(int(a),n) for a in k]); expected=js*(1 if n%4==1 else 1j)
        maxgcd_phase_err=max(maxgcd_phase_err,float(np.max(np.abs(z[k]-expected))))
        hard.append((n,int(sieve[n]),limited,js.tolist(),morph_features(z[k])))
    if n in (97,101,121,143,169,997,1009,1369,1517,1763,10403,10201):
        peaks=np.flatnonzero(np.abs(z[1:])**2>1.5)+1
        records.append(dict(n=n,prime=bool(sieve[n]),first_peak=int(peaks[0]) if len(peaks) else None,peak_height=float(np.max(np.abs(z[1:])**2)),limited_peak=float(np.max(np.abs(z[k])**2))))
# Forward split; model phase alone vs nonlinear representation. No hyperparameter tuning.
a=np.array([x[0] for x in hard]); y=np.array([x[1] for x in hard]); phase=np.array([x[3] for x in hard]); morph=np.array([x[4] for x in hard]); tr=a<=10000; te=a>10000
scores={}
for name,X in [('magnitude',a[:,None]),('jacobi',phase),('morph',morph),('jacobi_plus_morph',np.column_stack([phase,morph]))]:
    for modelname,model in [('LR',make_pipeline(StandardScaler(),LogisticRegression(max_iter=1000))),('RF',RandomForestClassifier(n_estimators=150,min_samples_leaf=5,random_state=42,n_jobs=2))]:
        model.fit(X[tr],y[tr]); scores[name+'_'+modelname]=float(roc_auc_score(y[te],model.predict_proba(X[te])[:,1]))
res=dict(n_evaluated=len(ns),primes=int(sieve[ns].sum()),composites=int(len(ns)-sieve[ns].sum()),full_correct=fullcorrect,max_identity_error=maxerr,fixed32_correct=fixedcorrect,hard_count=len(hard),hard_primes=int(y.sum()),hard_composites=int(len(y)-y.sum()),hard_fixed32_correct=int(sum(x[1]==x[2] for x in hard)),max_phase_identity_error=maxgcd_phase_err,train_counts=[int(tr.sum()),int(y[tr].sum())],test_counts=[int(te.sum()),int(y[te].sum())],auc=scores,examples=records,seconds=time.perf_counter()-start)
Path(__file__).with_name('results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
