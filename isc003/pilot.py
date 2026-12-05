import numpy as np, math, json
from pathlib import Path
N,Q,T=256,3329,256
rng=np.random.default_rng(20261205)
a=rng.integers(-1664,1665,(T,N),dtype=np.int64)
s=(rng.integers(0,2,(T,N,3)).sum(-1)-rng.integers(0,2,(T,N,3)).sum(-1)).astype(np.int64)
# Exact negacyclic multiplication independent of floating-point FFT.
def exact(a,s):
    c=np.convolve(a,s); return c[:N]-np.pad(c[N:],(0,1))
ref=np.stack([exact(x,y) for x,y in zip(a,s)])
# Twisted complex Fourier convolution: twist by exp(pi*i*j/N).
w=np.exp(1j*np.pi*np.arange(N)/N)
S=np.fft.fft(s*w,axis=1)
def wave(x): return (np.fft.ifft(np.fft.fft(x*w,axis=1)*S,axis=1)/w).real
out={"seed":20261205,"n":N,"q":Q,"products":T,"coefficients":T*N,"noise_model":"independent Gaussian output noise, sigma=worst_case_absolute_slice_bound * 2**(-b); ideal nearest-integer readout; no additional ADC error","target_union_bound":2**-40,"methods":{}}
for B in [2,4,16,256,2048]:
    L=math.ceil(math.log(1665,B))
    ds=[np.sign(a)*((np.abs(a)//B**j)%B) for j in range(L)]
    assert np.array_equal(sum(x*B**j for j,x in enumerate(ds)),a)
    M=[N*3*min(B-1,1664//B**j) for j in range(L)]
    values=[wave(x) for x in ds]
    er=max(float(np.max(np.abs(v-np.stack([exact(x,y) for x,y in zip(d,s)])))) for v,d in zip(values,ds))
    assert np.array_equal(sum(np.rint(v).astype(np.int64)*B**j for j,v in enumerate(values)),ref)
    bits=math.ceil(math.log2(2*max(M)*math.sqrt(2*math.log(2*N*L/(2**-40)))))
    res={"slices":L,"max_bound":max(M),"max_noiseless_fft_error":er,"sufficient_noise_bits_union_bound":bits,"runs":{}}
    for b in [8,12,16,20,24,28]:
        parts=[np.rint(v+rng.normal(0,m/2**b,size=v.shape)).astype(np.int64) for v,m in zip(values,M)]
        got=sum(x*B**j for j,x in enumerate(parts))%Q
        match=got==ref%Q
        res['runs'][b]={"correct_coefficients":int(match.sum()),"exact_products":int(match.all(axis=1).sum())}
    out['methods'][str(B)]=res
p=Path(__file__).with_name('results.json'); p.write_text(json.dumps(out,indent=2)); print(json.dumps(out,indent=2))
