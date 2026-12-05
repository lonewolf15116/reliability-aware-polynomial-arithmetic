import csv,json,statistics,sys
from collections import defaultdict
m=defaultdict(dict)
with open(sys.argv[1],newline='') as f:
    for r in csv.DictReader(f):
        mode=r['mode']; batch=int(r['batch']); n=int(r['operations']); dt=int(r['elapsed_ns'])
        assert n==1024 and dt>0 and batch not in m[mode]
        counts=[int(r[k]) for k in ('accept','repair','fallback')]
        assert all(x>=0 for x in counts) and sum(counts)==(0 if mode.startswith('native_') else n)
        m[mode][batch]=(dt/n/1000,counts)
assert len(m)==10 and all(set(b)==set(range(21)) for b in m.values())
result={}
for mode,b in m.items():
    vals=[v[0] for v in b.values()]; result[mode]={'mean_us':statistics.mean(vals),'median_batch_mean_us':statistics.median(vals),'path_counts':[sum(v[1][i] for v in b.values()) for i in range(3)]}
    if mode.startswith('hybrid_'):
        ref='native_cached' if '_cached_' in mode else 'native_full'; diffs=[m[ref][i][0]-b[i][0] for i in range(21)]
        result[mode].update({'remaining_candidate_budget_mean_us':statistics.mean(diffs),'positive_batches':sum(x>0 for x in diffs),'paired_batch_differences_us':diffs})
print(json.dumps({'status':'SCREEN_ONLY_NOT_HARDWARE_VALIDATION','note':'Candidate generation excluded; mixed fault distribution synthetic; live points use Linux getrandom. Means are measured mixed-workload batch averages.','modes':result},indent=2))
