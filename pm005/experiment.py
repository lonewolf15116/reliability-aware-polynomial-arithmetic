import numpy as np
import json, math
from pathlib import Path
N=10001
sieve=np.ones(N+1,dtype=bool); sieve[:2]=False
for p in range(2,math.isqrt(N)+1):
    if sieve[p]: sieve[p*p::p]=False

def counts(n):
    x=np.arange(n,dtype=np.int64)
    return np.bincount(x*x%n,minlength=n)

def run():
    totals={'integers':0,'primes':0,'composites':0,'hard_composites':0,'radius_errors':0,'moment_errors':0,'hard_errors':0}
    examples={}; direct_error=0.; direct_cases=0
    for n in range(3,N+1,2):
        c=counts(n); m=int(c.max()); q=int(c@c); prime=bool(sieve[n]); hard=not prime and all(n%p for p in (3,5,7,11,13,17,19,23,29,31))
        totals['integers']+=1; totals['primes' if prime else 'composites']+=1; totals['hard_composites']+=hard
        totals['radius_errors']+=(m==2)!=prime; totals['moment_errors']+=(q==2*n-1)!=prime; totals['hard_errors']+=hard and m<=2
        if n in [7,9,15,17,21,97,101,121,143,169,997,1009,1369,1517,1763,9409,9797]:
            examples[str(n)]={'max_multiplicity':m,'spectral_radius':math.sqrt(m),'sum_squared_multiplicities':q,'moment_excess':q-(2*n-1),'prime_reference':prime}
        if n<=101:
            A=np.zeros((n,n)); x=np.arange(n); A[x*x%n,x]=1
            H=np.block([[np.zeros_like(A),A.T],[A,np.zeros_like(A)]])
            eig=np.linalg.eigvalsh(H); direct_error=max(direct_error,abs(max(abs(eig))-math.sqrt(m))); direct_cases+=1
    return {'range':[3,N],'totals':totals,'examples':examples,'direct_eigensolver_cases':direct_cases,'direct_max_radius_error':direct_error}
if __name__=='__main__':
    out=run(); Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
