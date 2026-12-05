import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, scipy.sparse as sp, json, math
from scipy.sparse.linalg import splu
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from pathlib import Path
P=Path(__file__).parent
rng=np.random.default_rng(4104)
# Dimensionless hard-wall finite difference H=-Laplacian, grid h=.05.
h=.05; a=1.; b=.7; c=np.sqrt(a*a-b*b); eta=2.; energies=np.array([25,40,55,70,85,100.]); K=4; J=24
axis=np.arange(-1,1+h/2,h); xx,yy=np.meshgrid(axis,axis)
angles=2*np.pi*np.arange(J)/J
# phase-controlled source array near left focus; fixed physical positions.
# use a moderately wide source arc that fits both equal-area circle and ellipse.
src=np.column_stack((-c+.10*np.cos(angles),.24*np.sin(angles)))
# nearest unique grid sites, enforced below
obs=np.array([[c,0],[c,.10],[c,-.10]])
def geometry(aa,bb):
    mask=(xx/aa)**2+(yy/bb)**2<1-1e-10
    xy=np.column_stack([xx[mask],yy[mask]]); ids=np.full(mask.shape,-1); ids[mask]=np.arange(len(xy)); rows=[]; cols=[]
    for r,s in np.argwhere(mask):
        for dr,ds in [(1,0),(-1,0),(0,1),(0,-1)]:
            t,u=r+dr,s+ds
            if 0<=t<mask.shape[0] and 0<=u<mask.shape[1] and mask[t,u]: rows.append(ids[r,s]); cols.append(ids[t,u])
    H=(4*sp.eye(len(xy),format='csc')-sp.csc_matrix((np.ones(len(rows)),(rows,cols)),shape=(len(xy),len(xy))))/h**2
    def nearest(points,unique=False):
        out=[]
        for p in points:
            order=np.argsort(np.sum((xy-p)**2,axis=1)); out.append(next(int(i) for i in order if not unique or i not in out))
        return np.array(out)
    si=nearest(src,True); oi=nearest(obs); f=nearest([[-c,0],[c,0],[0,c/2]])
    # matching inputs, observation positions approximated by nearest lattice sites
    T=[]; mir=[]; residual=0.; maps=[]
    rhs=np.eye(len(xy),dtype=complex)[:,np.r_[oi,f[0]]]
    for E in energies:
        A=(E+1j*eta)*sp.eye(len(xy),format='csc')-H
        G=splu(A).solve(rhs); residual=max(residual,float(np.linalg.norm(A@G-rhs)/np.linalg.norm(rhs)))
        T.append(G[si,:3].T) # complex symmetric resolvent reciprocity
        # rank-one impurity Dyson correction at remote and off-focus probes
        U=100.; t=U/(1-U*G[f[0],3]); delta=t*G[:,3]**2
        mir.append([float(abs(delta[f[1]])),float(abs(delta[f[2]]))]); maps.append(-delta.imag/np.pi)
    return np.array(T).reshape(-1,J),np.array(mir),len(xy),residual,xy,np.array(maps),xy[si],xy[oi]
Te,me,ne,re,xy,maps,es,eo=geometry(a,b)
Tc,mc,nc,rc,_,_,cs,co=geometry(np.sqrt(a*b),np.sqrt(a*b))
# use exact quadratic phase values at fixed quantile sample indices (no factors in encoding).
nums=np.array([n for n in range(2001,12001,2) if all(n%p for p in [3,5,7,11,13,17,19,23,29,31])]); y=np.array([all(n%d for d in range(2,math.isqrt(int(n))+1)) for n in nums],int)
train=nums<=6000; test=~train
j=(nums[:,None]*np.arange(J)[None,:])//J
S=np.exp(2j*np.pi*((np.arange(1,K+1)[None,:,None]*j[:,None,:]**2)%nums[:,None,None])/nums[:,None,None])/np.sqrt(J)
# random projection has same shape and row norm as ellipse; fixed random seed
Tr=(rng.normal(size=Te.shape)+1j*rng.normal(size=Te.shape)); Tr*=np.linalg.norm(Te,axis=1)[:,None]/np.linalg.norm(Tr,axis=1)[:,None]
def complex_features(v): return np.concatenate([v.real.reshape(len(nums),-1),v.imag.reshape(len(nums),-1)],axis=1)
def response(T): return S@T.T
F={'magnitude':nums[:,None], 'raw_phase':complex_features(S)}
for name,T in [('ellipse',Te),('circle',Tc),('random',Tr)]:
    v=response(T); F[name+'_intensity']=np.log(np.abs(v.reshape(len(nums),-1))**2+1e-12); F[name+'_complex']=complex_features(v)
results={}; scores={}
for name,X in F.items():
    m=make_pipeline(StandardScaler(),LogisticRegression(C=1,max_iter=2000)); m.fit(X[train],y[train]); scores[name]=m.predict_proba(X[test])[:,1]; results[name]={'auc':float(roc_auc_score(y[test],scores[name])),'features':X.shape[1]}
# paired stratified bootstrap (exploratory, not confirmatory)
pos=np.flatnonzero(y[test]==1); neg=np.flatnonzero(y[test]==0); dif=[]; au=[]
for _ in range(1000):
    ix=np.r_[rng.choice(pos,len(pos),replace=True),rng.choice(neg,len(neg),replace=True)]; t=y[test][ix]; e=roc_auc_score(t,scores['ellipse_intensity'][ix]); au.append(e); dif.append(e-roc_auc_score(t,scores['random_intensity'][ix]))
result={'train':{'prime':int(y[train].sum()),'composite':int(train.sum()-y[train].sum())},'test':{'prime':int(y[test].sum()),'composite':int(test.sum()-y[test].sum())},'geometry':{'ellipse_sites':ne,'circle_sites':nc,'ellipse_residual':re,'circle_residual':rc,'energies':energies.tolist(),'eta':eta,'ellipse_impurity_abs_deltaG_remote_off':me.tolist(),'circle_impurity_abs_deltaG_remote_off':mc.tolist(),'ellipse_source_positions':es.tolist(),'circle_source_positions':cs.tolist(),'ellipse_receivers':eo.tolist(),'circle_receivers':co.tolist()},'results':results,'ellipse_intensity_auc_ci':np.quantile(au,[.025,.975]).tolist(),'ellipse_minus_random_intensity_ci':np.quantile(dif,[.025,.975]).tolist(),'limitations':['single grid, fixed energies, no convergence analysis','fixed hard wall and phase-driven source array, not STM simulation','circle nearest sites not exactly identical','exploratory logistic model, not complexity or hardware benchmark']}
(P/'results.json').write_text(json.dumps(result,indent=2)+'\n'); print(json.dumps({k:v for k,v in result.items() if k!='geometry'},indent=2)); print('sites',ne,nc,'residuals',re,rc,'mirage',me)
# Actual simulated impurity-induced LDOS map at largest remote response (not arithmetic encoded).
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
idx=int(np.argmax(me[:,0])); fig,ax=plt.subplots(figsize=(8,5.2)); val=maps[idx]; lim=np.max(np.abs(val)); p=ax.scatter(xy[:,0],xy[:,1],c=val,s=23,marker='s',cmap='coolwarm',vmin=-lim,vmax=lim); ax.scatter([-c,c],[0,0],marker='x',color='black',s=55); ax.set_aspect('equal'); ax.set(xlabel='x (dimensionless)',ylabel='y (dimensionless)',title=f'Impurity-induced LDOS change | E={energies[idx]:g}, η={eta:g}'); fig.colorbar(p,ax=ax,label='ΔLDOS'); fig.tight_layout(); fig.savefig(P/'corral_response.png',dpi=160); plt.close(fig)
