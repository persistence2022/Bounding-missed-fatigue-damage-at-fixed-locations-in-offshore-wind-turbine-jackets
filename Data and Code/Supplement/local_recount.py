from pathlib import Path
import sys, csv
from section_math import np,build,channels,rows,ranges,Y,Z,law

out=Path(sys.argv[1]).resolve()
out.mkdir(exist_ok=False,parents=True)
def save(name,data):
    with (out/name).open('w',encoding='utf-8-sig',newline='')as fp:
        wr=csv.DictWriter(fp,fieldnames=data[0]);wr.writeheader();wr.writerows(data)

D,I,ids=build()
assert ids[52]==[22,31]
ang=np.arange(64)*360/64
design=np.c_[np.ones(64),np.cos(np.deg2rad(ang)),np.sin(np.deg2rad(ang))]
series=rows(Z/'T_I/records.csv')
assert series==rows(Z/'T_D/records.csv')and len(series)==33
group=np.arange(51*64,52*64)
base=np.empty((2,3840));expected=np.empty((2,33,64));expected.fill(np.nan)
for i,map_name in enumerate(('T_I','T_D')):
    folder=Z/map_name
    base[i]=np.array([float(x['air']) for x in rows(folder/'fixed.csv')])
    assert np.allclose([float(r['theta_deg'])for r in rows(folder/'locations.csv') if r['section']=='52'],ang)
    with (folder/'record_values.csv').open(encoding='utf-8-sig')as fp:
        for row in csv.DictReader(fp):
            ix=int(row['position'])-1-51*64
            if 0<=ix<64:expected[i,int(row['slot'])-1,ix]=float(row['air'])
assert np.isfinite(expected).all()
scaled=[];w=[];calc=np.empty_like(expected)
scaled_error=0.
paired=0
for j,row in enumerate(series):
    assert int(row['slot'])==j+1
    a,b=channels(Y/'response/aligned'/row['record']/'base.outb')
    w.append(float(row['weight']))
    fields=[design@(I[52]@a),design@(D[52]@b)]
    for k,field in enumerate(fields):
        for p,v in enumerate(field):
            u=ranges(v)
            assert (u>0).all()
            v2=ranges(1.003*v)
            assert u.shape==v2.shape
            assert np.allclose(v2,1.003*u,rtol=1e-9,atol=1e-11)
            paired+=1
            for strength in (12.48,12.18,12.03):
                def amount(q):
                    z=q**3/10**strength
                    if strength>12.03:z=np.minimum(z,q**5/10**16.13)
                    return z.sum()*.5
                scaled_error=max(scaled_error,abs(amount(v2)/amount(1.003*u)-1))
            calc[k,j,p]=law(u).sum()/2
            scaled.append((k,j,p,u))
    if j in (0,10,21,32):print('completed histories',j+1,flush=True)
assert np.allclose(calc,expected,rtol=1e-8,atol=1e-14),np.max(abs(calc/expected-1))
assert np.allclose(np.einsum('ijk,j->ik',calc,w),base[:,group],rtol=1e-8,atol=1e-14)
assert paired==2*33*64 and scaled_error<1e-8
print('Recounted scaled records by angle',paired,'three curves, largest relative difference',scaled_error)
print('base error',np.max(abs(calc/expected-1)))


knee=10**((16.13-12.48)/2)
bank={}
for k in range(2):
    for p in range(64):
        triples=[(u,w[j]*.5)for i,j,z,u in scaled if i==k and z==p]
        u=np.concatenate([v for v,t in triples]);mass=np.concatenate([np.full(len(v),t)for v,t in triples])
        order=u.argsort();u=u[order];mass=mass[order]
        bank[k,p]=(u,np.r_[0,(mass*u**5/10**16.13).cumsum()],np.r_[np.cumsum((mass*u**3/10**12.48)[::-1])[::-1],0])
def score(k,z):
    vals=[]
    for p in range(64):
        u,a,b=bank[k,p];j=np.searchsorted(u,knee/z)
        vals.append(a[j]*z**5+b[j]*z**3)
    return np.array(vals)
assert np.allclose(np.vstack([score(i,1.)for i in range(2)]),base[:,group],rtol=1e-9,atol=1e-14)
other=base.copy();other[:,group]=-np.inf
target=other[0].max()
lo,hi=1.,1.003
assert score(0,lo).max()<target<score(0,hi).max()
for _ in range(55):
    mid=(lo+hi)/2
    if score(0,mid).max()<target:lo=mid
    else:hi=mid
low=(target/base[0,group].max())**.2
high=(target/base[0,group].max())**(1/3)
assert low<hi<high and hi<1.003
def label(p):return 'J%d-M%d'%tuple(ids[p//64+1])
log=[]
series_grid=rows(Z.parent/'factors/grid.csv')
for record in series_grid:
    z=float(record['gain'])
    result=base.copy();result[:,group]=np.vstack([score(k,z)for k in range(2)])
    if z in [1.,1.003]:
        direct=np.zeros((2,64))
        for i,j,k,u in scaled:direct[i,k]+=w[j]*law(z*u).sum()*.5
        assert np.allclose(result[:,group],direct,rtol=1e-10,atol=1e-13)
    ip,dp=result.argmax(axis=1)
    log.append(dict(common_M31_gain=z,static_end=label(ip),static_angle_deg=ang[ip%64],static_peak=result[0,ip],static_M31_peak=max(result[0,group]),static_best_other=target,dynamic_end=label(dp),dynamic_angle_deg=ang[dp%64],dynamic_peak=result[1,dp],dynamic_at_static=result[1,ip],loss_pct=100*(1-result[1,ip]/result[1,dp])))
    for key,field in [('static_peak','static_peak'),('static_M31_peak','static_M31'),('dynamic_peak','dynamic_peak'),('dynamic_at_static','dynamic_at_static'),('loss_pct','loss_pct')]:
        assert abs(log[-1][key]-float(record[field]))<1e-9
    assert (ip+1,dp+1)==(int(record['static_point']),int(record['dynamic_point']))
assert log[0]['static_end']=='J6-M36' and log[-1]['static_end']=='J22-M31'
assert all(t['dynamic_end']=='J14-M58' for t in log)
save('M31_sensitivity.csv',log)

crossing=rows(Z.parent/'factors/tie.csv')[0]
assert abs(hi-float(crossing['gain']))<1e-10
assert ang[score(0,hi).argmax()]==315
print('Air scores',calc.size,'scalings',len(log),'tie',hi,abs(hi-float(crossing['gain'])))
