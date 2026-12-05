"""ISC-001 toy spectral disclosure audit. Not a cryptographic scheme."""
import itertools, json, math, random
from collections import Counter
from pathlib import Path

# Exact characteristic polynomial of a path Hamiltonian, with diagonal v.
# Coefficients in ascending order; recurrence P_i=(z-v_i)P_{i-1}-P_{i-2}.
def charpoly(v):
    prev, cur = [], [1]
    for a in v:
        nxt = [0]*(len(cur)+1)
        for j,c in enumerate(cur):
            nxt[j] -= a*c
            nxt[j+1] += c
        for j,c in enumerate(prev): nxt[j] -= c
        prev,cur=cur,nxt
    return tuple(cur)

def trace2(p):
    return p[-2]**2-2*p[-3]

def recover(p, probes, delta=1):
    return [(trace2(q)-trace2(p)-delta*delta)//(2*delta) for q in probes]

def main():
    result={'model':'unit-weight path, binary diagonal, exact integer characteristic coefficients','exhaustive':[],'probe_recovery':[]}
    for n in (6,8,10,12,14):
        buckets=Counter(charpoly(v) for v in itertools.product((0,1),repeat=n))
        result['exhaustive'].append({'n':n,'secrets':2**n,'distinct_spectra':len(buckets),'singleton_secrets':sum(c for c in buckets.values() if c==1),'max_preimages':max(buckets.values()),'mean_candidates_uniform_secret':sum(c*c for c in buckets.values())/(2**n)})
    rng=random.Random(20261205)
    for n in (8,16,32,64):
        successes=0
        for _ in range(25):
            v=[rng.randrange(2) for _ in range(n)]
            p=charpoly(v)
            probes=[charpoly([x+(j==i) for j,x in enumerate(v)]) for i in range(n)]
            successes+=recover(p,probes)==v
        result['probe_recovery'].append({'n':n,'trials':25,'exact_recoveries':successes,'spectra_per_trial':n+1})
    Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
