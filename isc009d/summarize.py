import csv, json, statistics, sys
from collections import defaultdict
m=defaultdict(dict)
methods=("native","dmr","tmr","component_live","combined_live","combined_pregen")
with open(sys.argv[1], newline="") as f:
    for r in csv.DictReader(f):
        k=(r["method"],int(r["cache"]),int(r["mixed"]))
        b,n,dt=map(int,(r["batch"],r["operations"],r["elapsed_ns"]))
        counts=[int(r[f"path{i}"]) for i in range(3)]
        assert n==1024 and dt>0 and b not in m[k]
        assert min(counts)>=0 and sum(counts)==n
        m[k][b]=(dt/n/1000,counts)
assert set(m)=={(a,c,f) for a in methods for c in (0,1) for f in (0,1)}
assert all(set(v)==set(range(21)) for v in m.values())
out={}
for k,v in m.items():
    a,c,f=k
    vals=[v[i][0] for i in range(21)]
    d={"mean_us":statistics.mean(vals),"median_batch_mean_us":statistics.median(vals),
       "path_counts":[sum(v[i][1][j] for i in range(21)) for j in range(3)]}
    if a in ("component_live","combined_live","combined_pregen"):
        for ref in ("dmr","tmr"):
            dif=[m[ref,c,f][i][0]-v[i][0] for i in range(21)]
            d["vs_"+ref]={"mean_budget_us":statistics.mean(dif),"positive_batches":sum(x>0 for x in dif),
                          "fraction_of_baseline":statistics.mean(dif)/statistics.mean(m[ref,c,f][i][0] for i in range(21)),
                          "paired_differences_us":dif}
    out[f"{a}_cache{c}_mixed{f}"]=d
primary=out["combined_live_cache1_mixed1"]["vs_dmr"]
decision=("STOP_TESTED_FAULT_TOLERANCE_LATENCY" if primary["mean_budget_us"]<=0 else
          "CONDITIONAL_SCREEN_PASS" if primary["fraction_of_baseline"]>=0.1 and primary["positive_batches"]>=19 else "HOLD")
print(json.dumps({"status":"SCREEN_ONLY","decision":decision,"primary":primary,
                  "note":"Candidate generation excluded; synthetic output faults; paired batch means; no equivalent guarantees outside bounded replica fault model.","modes":out},indent=2))
