import math,json
from pathlib import Path
N,S,A=256,3,1664
F=10e-15 # illustrative Walden scaling, not device specification
RATE=250e6
FIXED=0.2e-6
PER_PASS=0.02e-6
BASES=[2,4,8,16,32,64,256,2048]
def model(B,k=40):
    L=1
    while B**L<=A:L+=1
    M=N*S*min(B-1,A)
    # two sided Gaussian tail bound and union over N*L readings
    p=math.ceil(math.log2(2*M*math.sqrt(2*math.log(2*N*L)+2*k*math.log(2))))
    # equivalent ENOB for full scale [-M,M] under assumed rms noise M/2**p
    enob=p-math.log2(math.sqrt(3))
    e_adc=F*2**enob*N*L
    def latency(C):return FIXED+L*(PER_PASS+math.ceil(N/C)/RATE)
    def lanes(target):return next((c for c in range(1,N+1) if latency(c)<target),None)
    return dict(base=B,slices=L,amplitude_bound=M,noise_bits=p,equivalent_enob=enob,adc_only_nJ=e_adc*1e9,latency_us={str(c):latency(c)*1e6 for c in (1,4,16,64)},min_lanes_4p2us=lanes(4.2e-6),min_lanes_1us=lanes(1e-6),fom_fJ_for_100nJ=100e-9/(2**enob*N*L)*1e15, fOM_fJ_for_30nJ=30e-9/(2**enob*N*L)*1e15)
results={str(k):[model(b,k) for b in BASES] for k in (40,64,128)}
for r in results['40']:print(r)
Path(__file__).with_name('results.json').write_text(json.dumps({'assumptions':dict(n=N,secret_bound=S,centered_max=A,adc_fom_J=F,sample_rate=RATE,fixed_seconds=FIXED,per_pass_seconds=PER_PASS,model='optimistic serialized slice readout; excludes programming, DAC, optical energy, digital reconstruction and security overhead except hypothetical fixed allowance'), 'results':results},indent=2))
