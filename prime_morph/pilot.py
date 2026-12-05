import numpy as np
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import roc_auc_score, balanced_accuracy_score
from math import isqrt
import json
from pathlib import Path

def sieve(N):
    a=np.ones(N+1,dtype=bool); a[:2]=False
    for p in range(2,isqrt(N)+1):
        if a[p]: a[p*p::p]=False
    return a

def features(n):
    # Two irrational phase encodings, same smooth coupled map for every n.
    # No prime labels, divisors, gcd, or n-dependent sample count.
    u=2*np.pi*np.remainder(n*np.sqrt(2),1.0)
    v=2*np.pi*np.remainder(n*np.sqrt(3),1.0)
    points=[]
    for _ in range(288):
        u,v=(u+0.71+0.83*np.sin(v))%(2*np.pi),(v+1.13+0.67*np.sin(u))%(2*np.pi)
        r=1+0.30*np.sin(3*u+v)+0.20*np.cos(5*v-u)
        points.append(np.stack([r*np.cos(u),r*np.sin(u),0.3*np.sin(v)],axis=1))
    xyz=np.stack(points[32:],axis=1)
    out=[]
    for a in [xyz[:,:,0],xyz[:,:,1],xyz[:,:,2],np.linalg.norm(xyz[:,:,:2],axis=2),np.linalg.norm(np.diff(xyz,axis=1),axis=2)]:
        power=abs(np.fft.rfft(a-a.mean(1,keepdims=True),axis=1))**2
        power=power[:,1:]; power/=np.maximum(power.sum(1,keepdims=True),1e-20)
        out.extend([a.mean(1),a.std(1),np.mean((a-a.mean(1,keepdims=True))**3,1),-(power*np.log(np.maximum(power,1e-20))).sum(1)/np.log(power.shape[1]),power.max(1),*[(power[:,i:j]).sum(1) for i,j in [(0,4),(4,16),(16,48),(48,power.shape[1])]]])
        for lag in [1,5,17]:
            z=a-a.mean(1,keepdims=True);out.append((z[:,:-lag]*z[:,lag:]).mean(1)/np.maximum(z.var(1),1e-20))
    return np.stack(out,1)

def main():
    n=np.arange(101,10001); n=n[np.all(n[:,None]%np.array([2,3,5,7])!=0,axis=1)]
    y=sieve(10000)[n].astype(int); train=n<=5000; test=~train
    hard=test & np.all(n[:,None]%np.array([11,13,17,19,23,29,31])!=0,axis=1)
    X=features(n); raw=np.column_stack([np.log(n),np.sin(2*np.pi*n*np.sqrt(2)),np.cos(2*np.pi*n*np.sqrt(2)),np.sin(2*np.pi*n*np.sqrt(3)),np.cos(2*np.pi*n*np.sqrt(3))]); residues=np.column_stack([n%p==0 for p in [11,13,17,19,23,29,31]])
    def evaluate(model,X,mask=test):
        model.fit(X[train],y[train]); prob=model.predict_proba(X[mask])[:,1]; return {'auc':float(roc_auc_score(y[mask],prob)),'balanced_accuracy':float(balanced_accuracy_score(y[mask],prob>=0.5))}
    def rf():return RandomForestClassifier(n_estimators=200,min_samples_leaf=8,max_features='sqrt',random_state=42,n_jobs=2,class_weight='balanced')
    def lr():return make_pipeline(StandardScaler(),LogisticRegression(max_iter=2000,class_weight='balanced',random_state=42))
    result={'counts':{s:{'total':int(m.sum()),'prime':int(y[m].sum()),'composite':int(m.sum()-y[m].sum())} for s,m in [('train',train),('test',test),('hard_test',hard)]},'feature_count':X.shape[1],'models':{}}
    for name,x,model in [('size_only',np.log(n)[:,None],lr),('phase_only_RF',raw,rf),('morph_LR',X,lr),('morph_RF',X,rf),('small_divisor_control',residues,lr)]:
        result['models'][name]={'test':evaluate(model(),x),'hard_test':evaluate(model(),x,hard)}
    # Positive control: cycle splitting using gcd, a known exact arithmetic identity.
    from math import gcd
    result['cycle_control']={'tested':999,'correct':sum((all(gcd(i,k)==1 for k in range(1,i)))==bool(sieve(1000)[i]) for i in range(2,1001))}
    print(json.dumps(result,indent=2)); Path(__file__).with_name('results.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
