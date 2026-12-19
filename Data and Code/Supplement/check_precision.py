from pathlib import Path
import itertools
import sys
import h5py
from section_math import np,build,channels,rows,Y,Z,law,ranges

folder=Path(sys.argv[1]).resolve()
with h5py.File(folder/'integrals.mat','r') as f:
    gains=f['gains'][()].ravel()
    pts=f['V'][:,0,:,:]
    cap=f['U'][:,:,0,:,:]
def file(name):
    return np.loadtxt(folder/(name+'.csv'),delimiter=',',skiprows=1,ndmin=2)
def costs(label):
    val=np.full((3840,33),np.nan)
    for row in rows(Z/label/'record_values.csv'):
        val[int(row['position'])-1,int(row['slot'])-1]=float(row['air'])
    assert np.isfinite(val).all() and (val>0).all()
    return val
def annual(x):
    return 52560*x.reshape(-1,11,3).mean(axis=-1)
def row(g):
    idx,=np.flatnonzero(gains==g)
    return idx
def data(x):
    return np.ascontiguousarray(x).reshape(-1,33)

I=costs('T_I')
D=costs('T_D')
j31=np.arange(51*64,52*64)
v=I.reshape(60,64,33)
q=1.00121
e=(q-1)/2
a=np.sqrt(.864)
r=q**4/(5*a**4-4*a**5)
H=r*((1+e)*np.maximum(v,np.roll(v,-1,1))+e*np.roll(v,32,1))
others=np.delete(H,[17,51],0).reshape(-1,33)
profile=np.genfromtxt(Z.parent/'readings/profiles/I18/grid_1024.csv',skip_header=1,delimiter=',')
a=profile[:,2:].reshape(33,1024,11,3).transpose(2,1,0,3)[:,:,:,0]
t=a[0,1014]
g=I[1151]
target=D[2913]
d=D.copy()
d[j31]*=1.004**5
gaps=[]
for j in range(len(gains)-1):
    u=pts[j,:,::16].T
    gaps.append(u[56]-(gains[j+1]/gains[j])**2*np.delete(u,56,axis=0))
criteria=[g-others,g-I[1088:1151],target-np.delete(d,2913,axis=0),g-pts[row(1.0025625),:,::16].T,
          pts[row(1.00275),:,896]-g,t-data(cap[row(1.003)].transpose(0,2,1)),
          pts[row(1.0032),:,900]-data(a[7:11]),t-others,np.vstack(gaps)]
states=rows(Z.parent/'factors/state_inputs.csv')
p=np.array([float(r['p_table'])for r in states])
normalized=np.array([float(r['p_bin_normalized'])for r in states])
eps=.00005
assert np.max(abs(normalized-p))<eps and abs(normalized.sum()-1)<1e-14
weights=set()
for top in itertools.combinations(range(11),5):
    for mid in set(range(11))-set(top):
        weights.add(tuple(0 if j==mid else 1 if j in top else -1 for j in range(11)))
P=p+eps*np.array(sorted(weights))
assert P.shape==(2772,11) and np.max(abs(P.sum(1)-1))<1e-14
proof=file('state_margins')
rr=file('state_radius')
contrasts=file('state_contrasts')
assert proof.shape==(9,7) and rr.shape==(41,5)
assert abs(rr[0,0])<1e-14 and abs(rr[-1,0]-eps)<1e-14
assert np.max(abs(contrasts[:,1]-p))<1e-14
assert (contrasts[:,0]==np.arange(4,26,2)).all()
counts=0
bound_error=0.
for k,pairs in enumerate(criteria):
    X=annual(pairs)
    assert k+1==proof[k,0] and len(X)==proof[k,1]
    least=np.empty(len(X))
    for i in range(0,len(X),120):
        raw=X[i:i+120]@P.T
        least[i:i+len(raw)]=raw.min(1)
        counts+=raw.size
    critical=least.argmin()
    assert least[critical]>0
    assert abs(least[critical]-proof[k,5])<1e-11
    assert abs(least[int(proof[k,2])-1]-least[critical])<1e-11
    nominal=X@p
    assert abs(nominal[int(proof[k,2])-1]-proof[k,3])<1e-11
    if k in (4,5):
        assert np.max(abs(X[int(proof[k,2])-1]-contrasts[:,k-2]))<1e-11
    if k in (3,4,5,6):
        ix={3:3,4:1,5:2,6:4}[k]
        values=(nominal+(rr[:,:1]/eps)*(least-nominal)).min(1)
        bound_error=max(bound_error,np.max(abs(values-rr[:,ix])))
    bound_error=max(bound_error,abs(least[critical]-proof[k,5]))
    print('Contrast',k+1,'rows',len(X),'least margin',least[critical])
assert bound_error<1e-11 and counts==66333960
dyn,_,ids=build()
after=[]
for rec in rows(Z/'T_D/records.csv'):
    _,b=channels(Y/'response/aligned'/rec['record']/'base.outb')
    a=np.array([1,2**-.5,-(2**-.5)])@(dyn[52]@b)
    after.append(law(ranges(a*1.003)).sum()*.5)
sample=annual(np.stack((D[1151],after,target)))
assert np.max(abs(sample.T-file('state_damage')[:,1:]))<1e-11
def ratios(U):
    old,new,pk=sample@U.T
    assert np.min(pk)>0
    return np.stack((1-old/pk,1-new/pk,(new-old)/pk),axis=-1)
a=ratios(P)
b=file('state_vertices')
assert np.array_equal(np.unique(np.rint((b[:,:11]-p)/eps).astype(int),axis=0),np.array(sorted(weights)))
assert np.max(abs(ratios(b[:,:11])-b[:,11:]))<1e-12
s=file('state_loss')
expected=np.column_stack((ratios(p),a.min(0),a.max(0)))
assert np.max(abs(expected-s[:,1:]))<1e-12
assert a[:,2].min()>.298195 and a[:,2].max()<.298296
for q in ('state_contrasts','state_margins','state_damage','state_loss','state_radius','state_vertices'):
    original=Z.parent/'factors'/(q+'.csv')
    assert np.allclose(file(q),np.loadtxt(original,skiprows=1,delimiter=',',ndmin=2),rtol=2e-10,atol=1e-11)
print('Vertex comparisons',counts,'maximum margin discrepancy',bound_error)
print('Loss at the original and raised factors and their paired difference',expected*100)
