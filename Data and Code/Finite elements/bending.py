import numpy as np, csv
from fields import MODELS, metadata, arrays, sample_data, models
from axial import sample, unit
R=305.

trial=np.array([
[[85,-86],[-95,95],[69,-69],[-70,72]],
[[83,-82],[-103,103],[73,-72],[-65,67]],
[[87,-86],[-92,92],[71,-70],[-71,70]],
[[81,-80],[-85,85],[69,-69],[-68,68]],
[[87,-87],[-89,88],[64,-63],[-62,62]],
[[82,-81],[-93,92],[67,-66],[-75,75]]],float)
published=np.array([[84,-84],[-93,93],[69,-68],[-69,69]],float)
published_fe=np.array([88.,-101.,47.,-52.])
labels=['chord_end','chord_centre','branch_end','branch_centre']
def export(name,rows):
    with (bench/name).open('w',newline='',encoding='utf8')as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def readout(tag):
    d=MODELS/'Bending'/tag
    cfg=metadata(d)
    z=sample_data('Bending',tag,'field');q=arrays(d/'probe.npz')
    arm0=q['ref'][0]
    residual=z['RF'].sum(0);moment=(np.cross(q['base'],z['RF'])+z['RM']).sum(0)
    eq=max(abs(residual[0]/15000),abs(residual[2]/15000-1),abs(moment[1]/(15000*arm0)+1))
    assert eq<1.e-7,(tag,eq)
    shell=cfg['family'].startswith('S')
    S=z['S'];g=q['group'];point=q['surface'];err=np.nan
    if shell:
        rot=z['dirs']
        ax=np.eye(3)[2-2*g];direction=point.copy();direction[g==0,2]=0;direction[g==1,0]=0
        assert ((ax*rot[:,0]).sum(1)>.999).all() and ((unit(direction)*rot[:,2]).sum(1)>.99).all()
        val=S[:,0,0]
    else:


        val=z['Sn'][np.arange(len(g)),2-2*g]
        v=np.zeros(len(g));a1=.5*(1+np.sqrt(3));a2=1-a1
        for k,outside in [(0,[4,5,6,7]),(1,[1,3,5,7])]:
            inside=[j for j in range(8)if j not in outside]
            x=S[g==k,:,2-2*k]
            v[g==k]=x[:,outside].mean(1)*a1+x[:,inside].mean(1)*a2
        err=np.linalg.norm(val-v)/np.linalg.norm(val)
        assert err<1.e-7,(tag,err)
        val=v
    x,y,zz=point.T
    radius=cfg['Rchord'];bR=cfg['Rtoe']
    leg=cfg['fillet']



    with (d/'bench.inp').open('r')as f:
        while next(f).strip().lower()!='*node':pass
        grid=np.array([list(map(float,next(f).strip().split(',')[1:]))for _ in range(cfg['nodes'])])
    V=grid[q['face']-1]
    assert abs(V.mean(1)-point).max()<1.e-7
    rho=np.hypot(V[:,:,1],V[:,:,2]);rho0=np.hypot(V[:,:,0],V[:,:,1])
    host=(g==0)&(np.max(abs(rho0-radius),1)<1.e-6)&(rho.min(1)>=bR+leg-1.e-6)
    bcond=V[:,:,0]-np.sqrt(np.maximum(0.,radius**2-V[:,:,1]**2))
    branch=(g==1)&(np.max(abs(rho-bR),1)<1.e-6)&(bcond.min(1)>=leg-1.e-6)
    exposed=host|branch
    readings=[];p=np.zeros(4);p2=np.zeros(4)
    for i in range(4):
        tube=i//2;sign=1-2*(i%2);mask=(g==tube)&(zz*sign>0)&exposed
        m=val[mask]
        if tube==0:
            circum=radius*np.arctan2(y[mask],x[mask])
            axial=zz[mask]*sign-bR-leg
            D=21.
        else:
            circum=bR*np.arctan2(y[mask],abs(zz[mask]))
            axial=x[mask]-radius-leg
            D=26.
        U=np.vstack([np.column_stack([circum,axial]),np.column_stack([-circum,axial])]);Y=np.tile(m,2)[:,None]
        for degree in [1,2]:
            left=sample(U,Y,np.array([0.,8.]),degree)[0]
            right=sample(U,Y,np.array([0.,D]),degree)[0]
            s=(D*left-8*right)/(D-8)
            if degree==1:p[i]=s
            else:p2[i]=s
            observed=trial[:,i]
            by_specimen=((observed[:,0]-observed[:,1])/2).reshape(3,2).mean(1)
            actual=by_specimen.mean()
            readings.append(dict(tag=tag,side=labels[i],order=degree,d1_mm=8,d2_mm=D,A_MPa=left,B_MPa=right,
                plus_MPa=s,minus_MPa=-s,measured_plus=observed[:,0].mean(),measured_minus=observed[:,1].mean(),
                antisym_mean=actual,antisym_sd_specimens=np.std(by_specimen,ddof=1),relative=s/actual-1,
                report_fe_plus=published_fe[i],mean_abs_test_error=np.mean(abs(s*np.array([1,-1])-observed))))
    ref=trial.mean(0)
    signs=p[:,None]*np.array([1.,-1.])

    stiff=30000*(arm0-R)**2/abs(z['U'][2])/1000
    info=dict(tag=tag,n=cfg['n'],layers=cfg['layers'],leg=cfg['fillet'],family=cfg['family'],support=cfg['bc'],
        ring=cfg['ring'],extra_mm=cfg['lever'],elements=cfg['elements'],nodes=cfg['nodes'],angle_or_jacobian=cfg['quality'],
        equilibrium=eq,stress_face_relative=err,Utip_z_mm=float(z['U'][2]),apparent_Nm_per_rad=stiff,
        all_signs=int((signs*ref>0).all()),critical=labels[np.argmax(abs(p))],
        signed_RMSE_MPa=np.mean((signs-ref)**2)**.5,relative_mean_abs=np.mean(abs(signs/ref-1)),
        max_recovery_change=max(abs(p2/p-1)),**dict(zip(labels,p)))
    return info,readings
def run(output):
    global bench
    bench=output/'ipb'
    bench.mkdir(parents=True,exist_ok=True)
    data=[];tab=[];jobs=[]
    for i,row in enumerate(trial):
        for k,v in enumerate(row):
            data.append(dict(specimen=1+i//2,branch_row=i%2+1,side=labels[k],plus_MPa=v[0],minus_MPa=v[1],
                    antisym_MPa=(v[0]-v[1])/2,even_MPa=(v[0]+v[1])/2))
    diff=trial.mean(0)-published
    print('difference to printed mean',diff)
    assert np.max(abs(diff))<.7
    export('gauge_reference.csv',data)
    for tag in models('Bending'):
        z,y=readout(tag);tab.extend(y);jobs.append(z)
        print(z['tag'], np.round([z[k] for k in labels],2),z['critical'], 'eq %.3g' % z['equilibrium'])
    export('readings.csv',tab);export('comparison.csv',jobs)
