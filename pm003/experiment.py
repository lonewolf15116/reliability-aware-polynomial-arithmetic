import numpy as np, json, math
from pathlib import Path
# Equal-amplitude, single-scattering ellipse model; distances from foci sum to 2a.
# DFT resolves an additional programmable linear phase ramp at the receiving focus.
nums=[97,101,121,143,169,221,997,1009,1369,1517,1763,10201,10403]
rows=[]; max_err=0.; harderr=0.; hard_count=0
for n in nums:
    j=np.arange(n,dtype=np.int64); theta=2*np.pi*j/n
    a=1.; b=.7; c=np.sqrt(a*a-b*b); x=a*np.cos(theta); y=b*np.sin(theta)
    path=np.hypot(x+c,y)+np.hypot(x-c,y)
    prop=np.exp(1j*23*(path-2*a))
    ks=sorted(set(range(1,33)) | {k for k in [11,13,37,41,101,103] if k<n})
    err=0.; first32=0.; probe={}
    for k in ks:
        chirp=np.exp(2j*np.pi*((k*j*j)%n)/n)
        energy=np.abs(np.fft.fft(chirp*prop)/np.sqrt(n))**2
        d=math.gcd(n,k); target=np.where(j%d==0,d,0)
        err=max(err,float(np.max(np.abs(energy-target))))
        if k<=32: first32=max(first32,float(np.max(np.abs(energy-1))))
        if k in [1,11,13,37,41,101,103]: probe[str(k)]={'focus_energy':float(energy[0]),'bright_channels':int(np.count_nonzero(energy>0.5)),'dark_channels':int(np.count_nonzero(energy<0.5))}
    prime=all(n%d for d in range(2,math.isqrt(n)+1)); hard=not prime and all(math.gcd(n,k)==1 for k in range(1,33))
    if hard: hard_count+=1; harderr=max(harderr,first32)
    max_err=max(max_err,err)
    rows.append({'n':n,'prime':prime,'hard_composite':hard,'first32_max_deviation_from_unit_energy':first32,'max_identity_error':err,'probes':probe})
result={'model':'equal-amplitude single-scattering ellipse plus programmable linear phase ramp; not a physical quantum-corral simulation','numbers':len(rows),'hard_composites':hard_count,'max_identity_error':max_err,'hard_max_deviation':harderr,'rows':rows}
Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
print(json.dumps({k:v for k,v in result.items() if k!='rows'},indent=2))
for r in rows: print(r['n'],r['prime'],r['hard_composite'],r['first32_max_deviation_from_unit_energy'],[(k,p['bright_channels'],round(p['focus_energy'],8)) for k,p in r['probes'].items() if p['dark_channels']])
