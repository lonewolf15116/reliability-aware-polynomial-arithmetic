"""Exact restricted endpoint-resolvent audit. No cryptographic security claim."""
from itertools import product
from collections import Counter
import json, math, pathlib

# z = E + i/4.  R_j = 4**j det(z I - H_j), a Gaussian integer.
# R_j = (4E + i - 4s_j) R_{j-1} - 16 R_{j-2}.
ENERGIES = (-2,-1,0,1,2,3)
PRECISIONS = (8,16,24)
SIZES = (8,12,16)

def round_ratio(a,b):
    # Exact nearest integer, ties to even (also for negative a).
    q,r=divmod(a,b)
    return q + int(2*r>b or (2*r==b and q%2!=0))

def responses(s):
    out=[]
    for E in ENERGIES:
        ar,ai=1,0; br,bi=0,0
        for bit in s:
            u=4*(E-bit)
            cr,ci=u*ar-ai-16*br, ar+u*ai-16*bi
            br,bi=ar,ai; ar,ai=cr,ci
        scale=4**len(s); den=ar*ar+ai*ai
        out.append((scale*ar,-scale*ai,den))
    return out

def fingerprint(resp,b):
    return tuple(round_ratio(num*(1<<b),den) for re,im,den in resp for num in (re,im))

def stats(c,N):
    return dict(distinct=len(c),max_bucket=max(c.values()),singletons=sum(v==1 for v in c.values()),
        optimal_original_guess=len(c)/N, random_preimage_success=sum(v*v for v in c.values())/N**2,
        random_100_preimage_success=sum((v/N)*(-math.expm1(100*math.log1p(-v/N)) if v<N else 1) for v in c.values()),
        effective_collision_bits=-math.log2(sum(v*v for v in c.values())/N**2))

def validate():
    import numpy as np
    rng=np.random.default_rng(20261205)
    errs=[]
    for d in (4,8,12,16):
        for _ in range(10):
            s=tuple(int(x) for x in rng.integers(0,2,d))
            H=np.diag(s)+np.diag(np.ones(d-1),1)+np.diag(np.ones(d-1),-1)
            rr=responses(s)
            assert rr==responses(s[::-1])
            for E,(a,b,c) in zip(ENERGIES,rr):
                ref=np.linalg.inv((E+.25j)*np.eye(d)-H)[-1,0]
                errs.append(abs(ref-complex(a/c,b/c)))
    assert max(errs)<1e-10
    return dict(direct_inverse_checks=len(errs),max_absolute_error=max(errs))

def run():
    out={'model':'path adjacency plus binary diagonal', 'energies':ENERGIES,'eta':'1/4','quantisation':'round(2**b * component), ties to even, no clipping','validation':validate(),'rows':[]}
    for d in SIZES:
        counters={b:Counter() for b in PRECISIONS}
        one=Counter()
        for s in product((0,1),repeat=d):
            r=responses(s)
            for b,c in counters.items(): c[fingerprint(r,b)]+=1
            one[fingerprint(r[2:3],8)]+=1
        for b,c in counters.items():
            out['rows'].append(dict(d=d,b=b,m=len(ENERGIES),**stats(c,2**d)))
        out['rows'].append(dict(d=d,b=8,m=1,energy=0,**stats(one,2**d)))
    pathlib.Path(__file__).with_name('results.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))
if __name__=='__main__': run()
