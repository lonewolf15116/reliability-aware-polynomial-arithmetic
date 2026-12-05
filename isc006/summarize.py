import csv, json, math, statistics as st
from pathlib import Path
p=Path(__file__).parent
profiles=json.loads((p.parent/'isc005/results.json').read_text())['rows']
# Freeze the relevant input data in the standalone output.
def load(name):
    data={}
    for row in csv.DictReader((p/name).open()):
        data.setdefault(int(row['mode']),{})[int(row['batch'])]=float(row['ns_per_operation'])/1000
    return data
out={}
for name in ['timings.csv','timings_lazy.csv']:
    data=load(name); med={k:st.median(v.values()) for k,v in data.items()}
    configs={'eager_1':(8,9,10),'eager_3':(11,12,13)}
    if 14 in med:configs.update(lazy_1=(14,15,16),lazy_3=(17,18,19))
    rows=[]
    for label,(a,r,f) in configs.items():
      for prof in profiles:
        pa,pr,pf=[prof[x]/prof['trials'] for x in ['accept','repair','fallback']]
        for baseline in [0,1]:
          cost=pa*med[a]+pr*med[r]+pf*(med[f]+med[baseline])
          margins=[data[baseline][i]-(pa*data[a][i]+pr*data[r][i]+pf*(data[f][i]+data[baseline][i])) for i in data[baseline]]
          rows.append(dict(policy=label,sigma=prof['sigma'],baseline='full' if baseline==0 else 'cached',weighted_digital_cost_us=cost,remaining_analogue_budget_us=med[baseline]-cost,positive_paired_batches=sum(x>0 for x in margins),batches=len(margins)))
    out[name]={'medians_us':med,'ranges_us':{k:[min(v.values()),max(v.values())] for k,v in data.items()},'weighted':rows}
    print(name)
    for r in rows:
      if r['sigma'] in [.1,.15,.18] and r['baseline']=='full':print(r['policy'],r['sigma'],round(r['weighted_digital_cost_us'],3),round(r['remaining_analogue_budget_us'],3),r['positive_paired_batches'])
P=2**61-1
out['verification']={'p':P,'degree_bound':510,'one_check_failure_upper_bound':510/P,'three_check_failure_upper_bound':(510/P)**3,'assumptions':'fixed candidate, independent uniform points, bounded integer coefficients, one attempt per fixed candidate; lazy policy may test two candidates, union bound'}
out['pilot_profiles']=profiles
(p/'summary.json').write_text(json.dumps(out,indent=2))
