from fields import MODELS, metadata, rowsave, arrays, sample_data
from cylinders import axes, unit, norm, angle, level, curve, local, R, radial, unitv, tube
import numpy as np
from scipy.spatial import cKDTree
import json
pi=np.pi
twopi=2*pi
def rotate(s,a,b):

    x,y,z=s[:,:,0],s[:,:,1],s[:,:,2]
    return np.stack([x*a*a+y*b*b+2*z*a*b,x*b*b+y*a*a-2*z*a*b,
                     (y-x)*a*b+(a*a-b*b)*z],axis=-1)
def ip_location(md,q,params):
    p=q['labels']-1;ip=q['ip']
    x=md['centroid'][p]
    if params['family']=='S4':
        faces=md['connectivity'][p]
        mask=faces[:,3]>0
        corner=np.array([[-1,-1],[1,-1],[1,1],[-1,1]])
        gp=corner[ip[mask]-1]/np.sqrt(3.)
        shp=(1+(gp[:,0:1]*corner[:,0]))*(1+(gp[:,1:2]*corner[:,1]))/4
        x[mask]=np.einsum('ij,ijk->ik',shp,md['xyz'][faces[mask]-1])
    else:assert np.all(ip==1)
    return x
def tangent(j,p):
    return unitv(p-np.outer(p@axes(j),axes(j)))
def coord(j,p):
    return np.column_stack([p@axes(j),angle(j,p)])
def normal(j,p):
    q=axes(j)
    return unit(p-(q@p)*q)
def gap(j,x,mode):
    z=axes(j);t=x@z
    v=norm(x-np.outer(t,z))-R(j,mode)
    return np.maximum(v,-t) if j else v
def monitor(tag):
    d=MODELS/'Junction'/tag
    info=metadata(d)
    md=arrays(d/'mesh.npz')
    q=sample_data('Junction',tag,'stress')
    x=ip_location(md,q,info);group=md['group'][q['labels']-1]
    o=q['dirs'].astype(float)
    applied=md['applied'].reshape(len(q['U']),-1)
    rf=q['RF'][:,-1,:];re=rf-md['expected']
    assert np.max(np.abs(q['U'][:,-1,:]))<1.e-14
    V=q['U'][:,:-1,:].reshape(len(q['U']),-1)
    work=applied@V.T
    rela=lambda a,b:np.linalg.norm(a)/np.linalg.norm(b)
    errs=[];epsbounds=[]
    for item in ['U','RF','S']:
        f=q[item].reshape(len(q['U']),-1)
        tmp=md['inputs'][-2:]/1e6@f[:-2]-f[-2:]
        errs.extend([rela(tmp[i],f[-2+i]) for i in range(2)])


        amp=np.abs(md['inputs'][-2:]/1.e6)@np.abs(f[:-2])+np.abs(f[-2:])
        epsbounds.extend([rela(tmp[i],amp[i])for i in range(2)])
    a=md['inputs'].shape[1]
    eigen=np.linalg.eigvalsh(.5*(work+work.T)[:a,:a])
    assert np.min(eigen)>0
    audit=dict(reaction=rela(re,md['expected']),reciprocity=rela(work-work.T,work),energy_min_J=eigen.min(),
        u_tp=errs[0],u_mix=errs[1],rf_tp=errs[2],rf_mix=errs[3],stress_tp=errs[4],stress_mix=errs[5])
    audit['max_backward']=max(epsbounds)
    assert max(epsbounds)<6.e-8 and max(errs[2:])<1e-7 and audit['reaction']<1.e-7 and audit['reciprocity']<1.e-7,audit
    mode=info['chord'];maps={};rr=[];remote={}
    for j in [0,*info['order']]:
        mask=group==j
        v=x[mask];abc=o[mask];ez=axes(j)
        rn=tangent(j,v)
        cos=(rn*abc[:,2]).sum(1)
        u=unitv(ez-np.outer(abc[:,2]@ez,[1.,1.,1.])*abc[:,2])
        p=np.sum(u*abc[:,0],axis=1);b=np.sum(u*abc[:,1],axis=1)
        assert np.min(cos)>.97 and np.min(p)>.97
        sig=rotate(q['S'][:,mask,:]/1.e6,p,b)



        hand=np.sign(np.cross(local(j)[2],local(j)[0])@local(j)[1])
        sig[:,:,2]*=-hand
        coords=coord(j,v)
        maps[j]=dict(x=v,c=coords,tree=cKDTree(v),stress=sig)
        rr.append([j,len(v),cos.min(),p.min(),np.min(abc[:,0]@ez)])
        if j==26:
            take=coords[:,0]>info['L']-.91
            d26,t=tube(j,mode)
            uniax=np.tensordot(ez,sig[:3,take,0],axes=1)
            ref=1/(np.pi*t*(d26-t))

            remote=dict(n=int(take.sum()),reference_MPa=ref,axial_MPa=uniax.mean(),
                std_MPa=uniax.std(),rel_error=uniax.mean()/ref-1)
    audit.update(remote)
    return md,info,audit,maps,rr
def signed_strip(j,host,phi,side,info,n=23,rule='interpolate'):
    mode=info['chord'];order=info['order'];prev=order[:order.index(j)]
    v=curve(j,phi,prev,mode)[0][0]
    sideid=host if side else j
    opp=j if side else host
    zs=axes(sideid);ns=normal(sideid,v);n2=normal(opp,v)
    w=unit(n2-ns*(ns@n2))
    k=local(sideid);phi0=float(angle(sideid,v))
    circum=-np.sin(phi0)*k[0]+np.cos(phi0)*k[1]
    m=np.array([zs@w,circum@w])
    arm_radius=R(j,mode,True);wall=tube(j,mode)[1]
    a=.2*np.sqrt(arm_radius*wall)
    b=.65*np.sqrt(arm_radius*wall)
    if side:
        host_radius=R(host,mode,True);T=tube(host,mode)[1]
        d=unit(axes(host)-axes(j)*(axes(j)@axes(host)))
        f=np.arccos(np.clip(abs(normal(j,v)@d),0,1))*2/pi
        if rule=='crown':f=0
        elif rule=='saddle':f=1
        b=(1-f)*.4*(arm_radius*wall*host_radius*T)**.25+f*pi*host_radius/36
    assert a<b
    t=np.r_[np.linspace(0,b,n),a,b]
    uv=np.array([zs@v,phi0])[None,:]+np.outer(t,m/np.array([1,R(sideid,mode)]))
    points=np.outer(uv[:,0],zs)+R(sideid,mode)*radial(sideid,uv[:,1])

    if sideid:
        start=order[:order.index(sideid)]
        own_margin=np.min(uv[:,0]-level(sideid,uv[:,1],start,mode)[0])
    else:own_margin=np.inf
    paired_gap=np.min(gap(opp,points,mode))
    other=[l for l in [0,*order] if l not in (j,host)]
    others=np.array([gap(l,points,mode) for l in other])
    free=np.min(others) if other else np.inf

    cross=np.any((others.min(axis=1)<-1.e-6)&(others.max(axis=1)>1.e-6)) if len(others) else False
    if own_margin< -1.e-7:state='off_shell'
    elif paired_gap< -1.e-6:state='inside_mate'
    elif cross:state='third_cross'
    elif free< -1.e-6:state='under_later'
    elif free<.02:state='near_third'
    else:state='open'
    return dict(k=sideid,other=opp,uv=uv[-2:],points=points[-2:],m=m,a=a,b=b,
        own=own_margin,pair_gap=paired_gap,clearance=free,state=state,at=v,third=other,
        covered=np.array([l for l,o in zip(other,others) if np.max(o)<0],int))
def recover(map_,spec,mode,h,i,degree=1,kappa=1):

    k=spec['k'];r=R(k,mode)
    uv=spec['uv'][i];xyz=spec['points'][i]
    _,indices=map_['tree'].query(xyz,k=min(96,len(map_['x'])))
    v=map_['c'][indices]-uv
    v[:,1]=((v[:,1]+pi)%twopi-pi)*r
    dist=norm(v)
    keep=gap(spec['other'],map_['x'][indices],mode)>-2.e-5
    for other in spec['third']:
        side=gap(other,xyz[None,:],mode)[0]
        keep&=np.sign(side)*gap(other,map_['x'][indices],mode)>-2.e-5
    ok=np.where(keep)[0]
    if len(ok)<5:return None
    kk=14 if degree==1 else 25
    kk=int(round(kk*kappa**2))
    sub=ok[np.argsort(dist[ok])][:kk]
    if len(sub)<(5 if degree==1 else 10):return None
    ids=indices[sub]
    span=dist[sub[-1]]
    s=max(h*.7,span*.58)
    w=np.exp(-.5*(dist[sub]/s)**2)
    u,v=(v[sub]/s).T
    X=np.column_stack([np.ones_like(u),u,v])
    if degree==2:X=np.column_stack((X,u*u,u*v,v*v))
    C=np.linalg.pinv(X*w[:,None])[0,:]*w
    assert abs(C.sum()-1)<1.e-8 and max(abs(C@X[:,1:]))<1.e-7

    stress=map_['stress'][:,ids,:]
    m=spec['m']
    Y=rotate(stress,*m)
    value=np.einsum('s,isk->ik',C,Y)
    return value,[len(ids),dist[sub[0]],span,norm(C),np.linalg.cond(X*w[:,None])]
def analyze(output,tag,N=1024,rule='interpolate',degree=1,kappa=1):
    d=output/'shell'/tag
    if rule!='interpolate' or degree!=1 or kappa!=1 or N!=32:
        d=d/('read_%d_%s_p%d_s%g'%(N,rule,degree,kappa))
    d.mkdir(parents=True,exist_ok=True)
    md,info,audit,maps,rr=monitor(tag)
    mode=info['chord'];order=info['order']; j=26; prev=order[:order.index(j)]
    positions=[];K=[];TA=[];TB=[];details=[]
    for ip in range(N):
        phi=2*pi*ip/N
        host=int(level(j,phi,prev,mode)[1][0])
        for side in [0,1]:
            t=signed_strip(j,host,phi,side,info,rule=rule);k=t['k']
            val=[recover(maps[k],t,mode,info['h'],i,degree,kappa) for i in (0,1)]
            state=t['state'];label='host' if side else 'brace'
            if any(y is None for y in val):
                hazard='no_stencil';wid=0
            else:
                (A,ra),(B,rb)=val
                a,b=t['a'],t['b']
                high=(b*A-a*B)/(b-a)
                hazard='ok'
                if max(ra[3],rb[3])>1.5 or max(ra[4],rb[4])>35 or max(ra[1],rb[1])>1.35*info['h']:hazard='one_sided'
                if state in ['off_shell','inside_mate','third_cross']:hazard='no_path'
                if hazard=='no_path':wid=0
                else:
                    K.append(high);TA.append(A);TB.append(B);wid=len(K)
                details.append([ip+1,label,*ra,*rb])
            positions.append([ip+1,ip*360/N,label,k,host,tube(k,mode)[1]*1000,state,hazard,wid,
                t['a'],t['b'],*t['m'],t['own'],t['pair_gap'],t['clearance'],*t['at'],*t['points'].ravel()])
    K=np.array(K);A=np.array(TA);B=np.array(TB)
    HS=np.einsum('pjr,jk->pkr',K[:,:-2,:],md['H'])
    test=np.einsum('pjr,ij->pir',K[:,:-2,:],md['inputs'][-2:]*1.e-6)-K[:,-2:,:]
    audit['projected_mix']=np.linalg.norm(test)/np.linalg.norm(K[:,-2:,:])
    assert audit['projected_mix']<4.e-7
    np.savez(d/'influence.npz',active=md['active'],tp=HS,unit=K[:,:-2,:],checks=K[:,-2:,:],
             A=A[:,:-2,:],B=B[:,:-2,:],basis=md['H'])
    hdr='id arm theta_deg face parent t_mm point_state interpolation'
    names='point theta_deg face arm parent t_mm point_state interpolation id a_m b_m dir_axis dir_angle own_margin pair_gap min_clearance x y z ax ay az bx by bz'
    rowsave(d/'locations.csv',names,positions)
    rowsave(d/'readouts.csv','point face nA minA spanA normA condA nB minB spanB normB condB',details)
    rowsave(d/'orientations.csv','arm n_ip min_outward min_axis_projected min_axis',rr)
    psel=[[p[8],p[3],p[1],p[2],p[4],p[5],p[6],p[7]]for p in positions if p[8]]
    for lab,data in [('interface',HS),('cuts',K[:,:-2,:])]:
        prefix=['O'] if lab=='interface' else [str(m)for m in md['active']]
        tags=[j+'_'+v for j in prefix for v in ['Fx','Fy','Fz','Mx','My','Mz']]
        for ix,what in enumerate(['normal','parallel','shear']):
            rowsave(d/(lab+'_'+what+'.csv'),hdr+' '+' '.join(tags),[p+list(q)for p,q in zip(psel,data[:,:,ix])])
    record=dict(report=audit,model=info,points=N,available=len(K),open=sum(v[6]=='open' and v[7]=='ok' for v in positions),
       rule=rule,degree=degree,kappa=kappa)
    (d/'sections.json').write_text(json.dumps(record,indent=2))
    print(tag,len(K),record['open'],'equil,recip,mixed,remote',*[round(float(audit[k]),10)for k in ('reaction','reciprocity','projected_mix','rel_error')])
