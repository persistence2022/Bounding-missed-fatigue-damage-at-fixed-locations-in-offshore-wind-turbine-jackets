from pathlib import Path
import numpy as np
import h5py
import sys
import csv

src=Path(sys.argv[1]).resolve()
study=Path(__file__).resolve().parent/'results'
def read(p):
    return np.genfromtxt(p,delimiter=',',skip_header=1,ndmin=2)
def worst(v):
    return v.reshape((-1,11,3)).min(2).sum(1)
def check(data,shape):
    assert data.shape==shape and np.isfinite(data).all() and data.min()>=0
with h5py.File(src/'integrals.mat','r') as f:
    w=f['w'][()].ravel()
    cal=np.round(f['cal'][()].ravel(),9)
    gains=f['gains'][()].ravel()
    b36=f['B36'][()][:,:,0]
    pv=f['pt'][()].ravel().astype(int)-1
    b0=float(f['base'][0,0])
    U=f['U'][()]
    V=f['V'][()]
check(U,(70,4,3,33,1024))
check(V,(70,3,33,1024))
assert np.array_equal(pv,[879,905,930]) and np.array_equal(cal,np.round(np.linspace(1,1.004,65),9))
assert len(np.unique(gains))==70 and np.all(np.diff(gains)>0)
assert np.allclose(w,read(study/'studies/T_I/records.csv')[:,4],rtol=1e-13)
assert np.all(np.ptp(w.reshape(11,3),axis=1)==0) and abs(w.sum()-52560)<1e-8
def profile(n):
    v=read(study/'readings/profiles'/n/'grid_1024.csv')
    assert np.array_equal(v[:,0],np.repeat(np.arange(1,34),1024))
    assert np.array_equal(v[:,1],np.tile(np.arange(1024)*360/1024,33))
    return v[:,2:].reshape(33,1024,11,3).transpose(2,3,0,1)
a=profile('I52')
assert np.allclose(a[0],V[0],rtol=1e-11,atol=1e-26)
assert np.allclose(a[7:11],U[0],rtol=1e-10,atol=1e-26)
assert np.allclose(b36,profile('I18')[0,:,:,1014],rtol=1e-11,atol=1e-26)
d=profile('D52')
b58=profile('D46')[0,:,:,521]
dyn=[]
for l in range(3):
    z=d[7:11,l,:,:].transpose(0,2,1).reshape(-1,33)
    dyn.append(float(worst((b58[l]-1.004**5*z)*w).min()))
assert min(dyn)>0
front=read(study/'readings/frontier/frontier.csv')
assert b0==front[4,1] and b0>.999 and front[3,2]<.999
m=read(src/'mixtures.csv')
t=read(src/'retention.csv')
assert len(t)==192 and np.array_equal(t[:,0],np.repeat(cal[:-1],3))
assert np.array_equal(t[:,1],np.repeat(cal[1:],3)) and np.array_equal(t[:,2],np.tile([1,2,3],64))
assert np.all(t[:,3]==4096) and int(t[:,4].sum())==len(m)
assert (m[:,7:]>=0).all() and np.max(abs(m[:,7:].sum(1)-1))<1e-11
q=0
global_slack=np.inf
choice=0
multi=0
for a,b,l,n,mix,arc,corner,value,static,dynamic,baseline,joint in t:
    j,=np.where(gains==a)[0]
    h=b/a
    ell=int(l)-1
    B=np.vstack((b36[ell]/h**3,V[j,ell][:,pv].T))
    z=U[j,:,ell].transpose(0,2,1).reshape(-1,33)
    target=static*h**2
    assert abs(static-(value/h**2-2e-9))<1e-13 and joint==min(static,baseline,dynamic)
    assert baseline==b0 and dynamic>1 and static>.999
    margins=np.column_stack([worst(w*(s-target*z))for s in B])
    best=margins.max(axis=1)
    chosen=m[q:q+int(mix)]
    assert (chosen[:,:3]==[a,b,l]).all()
    ix=(chosen[:,4].astype(int)-1)*1024+chosen[:,3].astype(int)-1
    assert len(set(ix))==len(chosen) and min(ix)>=0 and max(ix)<4096
    coef=chosen[:,7:]
    coef=coef/coef.sum(1)[:,None]
    mixed=worst(w*(coef@B-target*z[ix]))
    assert np.all(worst(w*(coef@B-chosen[:,5,None]*z[ix]))>-1e-11)
    assert np.max(chosen[:,6]-chosen[:,5])<2e-7
    best[ix]=np.maximum(mixed,best[ix])
    assert best.min()>1e-12
    global_slack=min(global_slack,float(best.min()))
    choice+=len(best)
    q+=int(mix)
    multi+=np.sum((coef>1e-10).sum(1)>1)
assert q==len(m) and choice==64*3*4*1024
for label in ('retention','continuous','grid','tie'):
    new=read(src/(label+'.csv'))
    original=read(study/'factors'/(label+'.csv'))
    assert new.shape==original.shape and np.allclose(new,original,rtol=1e-9,atol=1e-10),label
limits=read(src/'continuous.csv')
assert limits[limits[:,0]==1.0031,7]<0 and limits[limits[:,0]==1.003125,6]>0
assert np.all(limits[:,8]<limits[:,9])
print('Gain bins',len(cal)-1,'static inequalities',choice,'LP rows',q,'multiple positive coefficients',int(multi))
print('Smallest static residual',global_slack,'smallest dynamic residual',min(dyn))
print('Joint lower fraction',t[:,11].min(),'unperturbed four-point upper bound',front[3,2])

from scipy.optimize import linprog
sub=read(src/'subdivision.csv')
assert sub.shape==(7,5) and np.allclose(sub,read(study/'factors'/'subdivision.csv'),rtol=1e-9,atol=1e-10)
assert np.array_equal(sub[:,0],2**np.arange(7))
assert np.all(np.diff(sub[:,3])<0) and np.allclose(sub[:,2],1-sub[:,3]/1e4)
assert sub[-1,2]==t[:,11].min()
assert np.allclose(sub[:,1]*sub[:,0],.4,rtol=1e-12) and np.all(sub[:,4]==2)
assert np.all(sub[:,2]<b0)
c=np.r_[np.zeros(4),-np.ones(11)]
matrix=np.repeat(np.eye(11),3,axis=0)
Aeq=np.array([np.r_[np.ones(4),np.zeros(11)]])
solves=0
for count,_,lb,_,_ in sub[:-1]:
    mesh=cal[::64//int(count)]
    minimum=np.inf
    for a,b in zip(mesh,mesh[1:]):
        j,=np.where(gains==a)[0]
        h=b/a
        for ell in range(3):
            goal=lb*h**2
            B=np.vstack((b36[ell]/h**3,V[j,ell][:,pv].T))
            z=U[j,:,ell].transpose(0,2,1).reshape(-1,33)
            margins=np.column_stack([worst(w*(s-goal*z)) for s in B]).max(1)
            partial=m[(m[:,0]==a)&(m[:,2]==ell+1)]
            ix=(partial[:,4].astype(int)-1)*1024+partial[:,3].astype(int)-1
            blend=partial[:,7:]/partial[:,7:].sum(1)[:,None]
            margins[ix]=np.maximum(margins[ix],worst(w*(blend@B-goal*z[ix])))
            for entry in np.flatnonzero(margins<=1e-12):
                target=z[entry]*goal*w
                scale=target.mean()
                lp=linprog(c,np.column_stack((-(B*w).T/scale,matrix)),-target/scale,Aeq,[1],
                           bounds=[(0,None)]*4+[(None,None)]*11,method='highs',
                           options={'primal_feasibility_tolerance':1e-10,'dual_feasibility_tolerance':1e-10})
                assert lp.success
                weights=np.maximum(0,lp.x[:4])
                weights/=weights.sum()
                margins[entry]=worst(w*(weights@B-goal*z[entry]))[0]
                solves+=1
            minimum=min(minimum,margins.min())
    assert minimum>0
    print('Subintervals',int(count),'lower fraction',lb,'minimum residual',minimum,flush=True)
print('Additional mixtures solved',solves)
