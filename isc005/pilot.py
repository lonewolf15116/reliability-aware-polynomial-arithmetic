import numpy as np, random, json, math
from pathlib import Path
P=2**61-1; N=256; D=2*N-1; R=3
POW={pow(R,j,P):j for j in range(D)}
assert len(POW)==D

def ev(a,r):
    v=0
    for x in reversed(a): v=(v*r+int(x))%P
    return v

def synd(a,b,c,r):return (ev(a,r)*ev(b,r)-ev(c,r))%P

def repair(a,b,y, rng):
    d0=synd(a,b,y,1); d1=synd(a,b,y,R)
    z=y.copy(); mode='accept'
    if d0 or d1:
        if not d0: return None,'fallback'
        j=POW.get(d1*pow(d0,-1,P)%P)
        e=d0 if d0<=P//2 else d0-P
        if j is None or abs(e)>8: return None,'fallback'
        z[j]+=e;mode='repair'
    # independent fresh check, after candidate is fixed
    r=rng.randrange(P)
    if synd(a,b,z,r): return None,'fallback'
    return z,mode

def main():
    rng=np.random.default_rng(20261205); check=random.Random(519)
    trials=1000; sigmas=[.10,.15,.18,.20,.25,.30]; rows=[]
    for sigma in sigmas:
        counts={'accept':0,'repair':0,'fallback':0,'incorrect_accepted':0,'zero_error':0,'one_error':0,'multi_error':0}
        for _ in range(trials):
            a=rng.integers(-1664,1665,N,dtype=np.int64)
            b=rng.integers(0,2,(2,3,N),dtype=np.int64).sum(axis=1); b=b[0]-b[1]
            c=np.convolve(a,b)
            # synthetic additive output noise, not a simulated photonic device
            y=np.rint(c+rng.normal(0,sigma,D)).astype(np.int64)
            errors=np.count_nonzero(c!=y)
            counts[['zero_error','one_error','multi_error'][min(errors,2)]]+=1
            z,mode=repair(a,b,y,check);counts[mode]+=1
            if z is not None and not np.array_equal(c,z):counts['incorrect_accepted']+=1
        rows.append(dict(sigma=sigma,trials=trials,**counts))
    out=dict(model='full integer linear convolution with iid Gaussian coefficient readout noise; not hardware',seed=20261205,verification_seed=519,p=P,n=N,rows=rows)
    Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
