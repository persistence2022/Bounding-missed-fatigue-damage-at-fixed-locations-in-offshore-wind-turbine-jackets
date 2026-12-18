import numpy as np, csv
from scipy.spatial import cKDTree
from fields import MODELS, metadata, arrays, sample_data, models
pi=np.pi
R=219.1/2; T=8.2;r=114.3/2;t=8.5
W=350.;end=R+120.
E=207000.;nu=.30; quarter_area=pi*t*(2*r-t)/4.
def unit(x):return x/np.linalg.norm(x,axis=-1,keepdims=True)
def sect(R0,r0,phi):

    y=r0*np.cos(phi);z=r0*np.sin(phi);alpha=np.arcsin(y/R0)
    q=np.stack([R0*alpha,z],axis=-1)
    direction=unit(np.stack([np.cos(phi)*np.cos(alpha),np.sin(phi)],axis=-1))
    return q,direction
angles=[0.,22.5,45.,90.]

obs=np.array([[4,15,17.28,1.49,19.87,1.72],[3,23,14.76,1.50,16.98,1.73],
              [3,22,8.77,1.01,10.10,1.17],[1,4,2.15,.26,2.53,.31]])
def export(name,t):
    with (bench/name).open('w',newline='',encoding='utf-8')as f:
        w=csv.DictWriter(f,fieldnames=list(t[0].keys()));w.writeheader();w.writerows(t)
def read(tag):
    d=MODELS/'Axial'/tag
    k=metadata(d)
    data=sample_data('Axial',tag,'field');loc=arrays(d/'probe.npz')
    F=-data['RF'][:,0].sum()
    F0=data['tipR'][:,0].sum() if k['cap']!='traction' else quarter_area
    err=abs(F-F0)/F0;assert F0>0 and err<1.e-7,(tag,err)
    assert np.max(np.abs(data['U'][:,0]))<1.e-10
    stress=F0/quarter_area
    Z=loc['surface']
    a=np.arctan2(Z[:,1],Z[:,0])
    x=np.column_stack([k['Rchord']*a,Z[:,2]])
    er=np.stack([np.cos(a),np.sin(a),np.zeros(len(Z))],axis=1)
    ec=np.stack([-np.sin(a),np.cos(a),np.zeros(len(Z))],axis=1)
    ez=np.tile([0.,0.,1.],(len(Z),1))
    S=data['S']/stress
    if k['family'].startswith('S'):
        basis=data['dirs'];assert (er*basis[:,2]).sum(1).min()>.99


        axial=unit(ez-basis[:,2,2:3]*basis[:,2])
        tang=np.cross(axial,basis[:,2]);assert (tang*ec).sum(1).min()>.99
        xform=np.stack([tang,axial],1) @ basis[:,:2].transpose(0,2,1)
        assert np.max(abs(np.linalg.det(xform)-1))<2.e-5
        s2=S[:,0,[0,2,2,1]].reshape(-1,2,2)
        q=xform@s2@xform.transpose(0,2,1)
        surf=np.column_stack([q[:,0,0],q[:,1,1],q[:,0,1],np.zeros(len(q))])
    else:


        A=.5*(1+np.sqrt(3));B=1-A
        F=A*S[:,4:].mean(1)+B*S[:,:4].mean(1)
        F=F[:,[0,3,4,3,1,5,4,5,2]].reshape(-1,3,3)
        Q=np.stack([ec,ez,er],axis=1)
        q=Q@F@Q.transpose(0,2,1)
        surf=np.column_stack([q[:,0,0],q[:,1,1],q[:,0,1],q[:,2,2]])

    y=[];v=[]
    for i in [-1,1]:
        for j in [-1,1]:
            y.append(x*[i,j]);v.append(surf*[1,1,i*j,1])
    z=dict(tag=tag,type=k['family'],elements=k['elements'],n=k['n'],h_mm=k['circumferential_step_mm'],
           layers=k['layers'],leg_mm=k['fillet'],end=k['cap'],load_N=F0,nominal_MPa=stress,
           tip_mean_mm=data['tipU'][:,0].mean(),reaction_relative=err,jacobian_or_alignment=k['quality'])
    return k,z,np.vstack(y),np.vstack(v)
def sample(x,y,q,order):
    n={1:14,2:24}[order]
    dist,ind=cKDTree(x).query(q,k=n)
    span=dist[-1]
    a,b=((x[ind]-q)/span).T
    wt=np.exp(-.5*(dist/(.58*span))**2)
    V=np.column_stack([np.ones(n),a,b] if order==1 else [np.ones(n),a,b,a*a,b*b,a*b])
    h=np.linalg.lstsq(V*wt[:,None],y[ind]*wt[:,None],rcond=None)
    assert h[2]==V.shape[1]
    return h[0][0]
def compare(tag):
    params,z,x,y=read(tag)
    records=[]
    for order,shift,use_nominal in [(1,0.,False),(2,0.,False),(1,1.1,False),(1,1.1,True)]:
        for angle,ob in zip(angles,obs):
            q,vec=sect(params['Rchord'],params['Rtoe'],angle*pi/180)
            d1=4.42;d2=9.56+(10.29-9.56)*angle/90.
            if shift and angle>0:continue
            def direct(d):
                xx,zz,xz,rr=sample(x,y,q+vec*d,order)
                normal=vec@np.array([[xx,xz],[xz,zz]])@vec
                along=xx+zz-normal
                principal=(xx+zz)/2+np.hypot((xx-zz)/2,xz)
                return np.array([normal-nu*(along+rr),principal,normal,along,rr])
            left,right=direct(d1),direct(d2+shift)
            wd=d2 if use_nominal else d2+shift
            e,p,n,al,tr=(wd*left-d1*right)/(wd-d1)
            ns,ng,em,es,pm,ps=ob
            record=dict(tag=tag,angle_deg=angle,fit_degree=order,gauge_1_mm=d1,gauge_2_mm=d2+shift,assumed_2_mm=wd,
                  specimens=int(ns),locations=int(ng),SNCF_mean=em,SNCF_sd=es,calculated_SNCF=e,SNCF_relative=e/em-1,
                  SNCF_standardized=(e-em)/es,corrected_SCF_mean=pm,corrected_SCF_sd=ps,principal_SCF=p,
                  ratio_to_corrected_minus_one=p/pm-1,normal=n,tangent=al,radial=tr,SNCF_1=left[0],SNCF_2=right[0])
            records.append(record)
    return z,records
def run(output):
    global bench
    bench=output/'benchmark'
    bench.mkdir(exist_ok=True,parents=True)
    jobs=[];allrows=[];tab=[];metrics=[]
    for tag in models('Axial'):
        z,r=compare(tag);jobs.append(z);allrows.extend(r);tab.extend(r[:4])
        m=np.array([q['SNCF_relative']for q in r[:4]]);y=np.array([q['calculated_SNCF']for q in r[:4]])
        print('%-8s'%tag,'SNCF',np.round(y,3),'rel%',np.round(100*m,1), 'principal',np.round([q['principal_SCF']for q in r[:4]],3))
        metrics.append(dict(tag=tag,average_relative_abs=np.mean(abs(m)),relative_RMS=np.sqrt(np.mean(m**2)),
                            unweighted_RMSE=np.sqrt(np.mean((y-obs[:,2])**2)),
                            max_abs_standardized=max(abs(q['SNCF_standardized'])for q in r[:4]),
                            saddle_directional=y[0],saddle_principal=r[0]['principal_SCF'],
                            saddle_corrected_displacement=r[8]['calculated_SNCF'],saddle_nominal_displacement=r[9]['calculated_SNCF'],
                            shift_error_relative=r[9]['calculated_SNCF']/r[8]['calculated_SNCF']-1,
                            max_change_second_order=max(abs(a['calculated_SNCF']/b['calculated_SNCF']-1)for a,b in zip(r[4:8],r[:4]))))
    export('checks.csv',jobs);export('directional.csv',tab);export('sensitivity.csv',allrows);export('metrics.csv',metrics)
