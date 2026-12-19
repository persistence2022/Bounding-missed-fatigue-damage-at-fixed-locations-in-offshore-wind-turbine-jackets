from pathlib import Path
import sys
out=Path(sys.argv[1]).resolve()
out.mkdir(exist_ok=False,parents=True)
pkg=Path(__file__).resolve().parents[1]
import csv,math
a=pkg
def read(p):
    with p.open(encoding='utf-8-sig',newline='')as f:return list(csv.DictReader(f))
def fields(p,keys):
    ret={}
    for s in p.read_text('utf-8-sig',errors='replace').splitlines():
        v=s.split()
        if len(v)>1 and v[1] in keys:
            assert v[1] not in ret
            ret[v[1]]=float(v[0])
    assert set(keys)==set(ret)
    return [ret[k]for k in keys]
def num(x,y):assert abs(float(x)-float(y))<1e-9,(x,y)
env=read(a/'Analysis/inputs/environment.csv')
assert len(env)==11 and env==read(a/'Supplement/inputs/environment.csv')
factor=(10/150)**.11
def surv(hub):return math.exp(-((hub*factor/9.409)**2.029))
mass=surv(3)-surv(25)
def hmode(u):
    shape=2.136+.013*u**1.709
    scale=1.816+.024*u**1.787
    return scale*((shape-1)/shape)**(1/shape)
def tmode(u,H):
    tbar=8+1.938*H**.486
    ubar=2.5+3.001*H**.745
    mu=tbar*(1-.255*(u-ubar)/ubar)
    cv=-.001+.316*math.exp(-.145*H)
    return mu/(1+cv*cv)**1.5
jobs=read(a/'Analysis/inputs/jobs.csv')
assert len(jobs)==56
sim=a/'Simulation'
summary=[];annual=[];wave_files=[];nwind=set()
for j,e in enumerate(env,1):
    U,u,H,T,p=[float(e[k])for k in ('Uhub_ms','Uw_ms','Hs_m','Tp_s','probability')]
    assert U==2*j+2
    r=U*factor
    assert round(r,2)==u
    pr=(surv(U-1)-surv(U+1))/mass
    num(round(pr,4),p)
    hh=hmode(r);t1=tmode(r,H);t2=tmode(r,hh)
    ncase=0
    for job in [x for x in jobs if int(x['group'])==j]:
        rec=job['record'];phase=job['series']
        fs=sim/'cases'/phase/rec/'sea.dat'
        assert fields(fs,['WaveHs','WaveTp','WaveDir'])==[H,T,float(job['heading'])]
        fw=sim/'TurbSim'/(rec+'.inp')
        assert fields(fw,['HubHt','RefHt','URef','PLExp'])==[150,150,U,.11]
        nwind.add(fw);wave_files.append(fs)
        if phase=='aligned':num(job['annual_blocks'],52560*p/3)
        ncase+=1
    summary.append(dict(state=j,Uhub_ms=U,U10_table=u,U10_power=r,Hs_input_m=H,Hs_mode_2013_m=hh,Hs_input_minus_mode=H-hh,Tp_input_s=T,Tp_mode_at_input_Hs_s=t1,Tp_input_minus_mode=T-t1,Tp_mode_at_2013_Hs_mode_s=t2,p_table=p,p_bin_normalized=pr,p_unconditional=pr*mass,annual_blocks=52560*p,cases_verified=ncase))
assert len(set(wave_files))==len(jobs)==56 and len(nwind)==33
assert set(wave_files)==set((sim/'cases').rglob('sea.dat'))
num(sum(s['p_table']for s in summary),1);num(sum(s['p_bin_normalized']for s in summary),1)
with (out/'state_inputs.csv').open('w',encoding='utf-8-sig',newline='') as dest:
    writer=csv.DictWriter(dest,fieldnames=summary[0].keys());writer.writeheader();writer.writerows(summary)

Y={};gain={}
for tag in ['T_D','T_I']:
    folder=a/'Supplement/results/studies'/tag
    rec=read(folder/'records.csv')
    assert len(rec)==33
    y=[[0.]*3840 for i in range(2)]
    with (folder/'record_values.csv').open('r',encoding='utf-8-sig',newline='')as data:
        for row in csv.DictReader(data):
            j=int(row['position'])-1;s=int(row['slot'])-1;g=int(rec[s]['group'])-1
            d=float(row['air'])
            y[0][j]+=float(rec[s]['weight'])*d
            y[1][j]+=17520*summary[g]['p_bin_normalized']*d
    assert all(abs(y[0][j]-float(r['air']))<1e-10 for j,r in enumerate(read(folder/'fixed.csv')))
    Y[tag]=y
for j,name in enumerate(['reference','unrounded_bin_weight_test']):
    dy=Y['T_D'][j];iy=Y['T_I'][j];ip=iy.index(max(iy));dp=dy.index(max(dy))
    gain[name]=dict(I_grid=ip+1,D_grid=dp+1,I_peak=max(iy),D_peak=max(dy),air_loss_pct=100*(1-dy[ip]/max(dy)))

assert gain['reference']['I_grid']==gain['unrounded_bin_weight_test']['I_grid']==1152
assert gain['reference']['D_grid']==gain['unrounded_bin_weight_test']['D_grid']==2914
with (out/'weights.csv').open('w',encoding='utf-8',newline='')as f:
    wr=csv.DictWriter(f,fieldnames=['allocation','probability_mass',*gain['reference']])
    wr.writeheader()
    for name,x in gain.items():
        wr.writerow(dict(allocation=name,probability_mass=mass,**x))
print(mass,gain)
import math, csv, sys, json, hashlib, platform
import numpy as np
from decimal import Decimal as D, getcontext
from collections import defaultdict
getcontext().prec=80
a=pkg/'Analysis'/'inputs'
b=pkg/'Supplement'/'results'
inp={}
def blob(p):
    assert p.is_file()
    return p
def read(p):
    with blob(p).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def write(n,rows):
    with (out/n).open('w',encoding='utf-8-sig',newline='') as f:
        w=csv.DictWriter(f,rows[0].keys());w.writeheader();w.writerows(rows)
def integer(x):
    assert float(x).is_integer()
    return int(float(x))
def indexed(f,key):
    r=read(a/'structure'/f)
    d={integer(x[key]):x for x in r}
    assert len(d)==len(r)
    return d
def nearly(x,y,tol=1e-9):
    assert abs(float(x)-float(y))<tol,(x,y)
members=indexed('members.csv','member')
nodes=indexed('nodes.csv','joint')
props=indexed('properties.csv','prop')
section=read(a/'table_A1.csv')
assert len(section)==60 and [int(s['row']) for s in section]==list(range(1,61))
def xyz(j):return np.array([float(nodes[j][k]) for k in ('X_m','Y_m','Z_m')])
geom=[];flag=set();name={}
for r in section:
    idx,j,m,o,h,u=map(int,[r[k] for k in ('row','joint','member','opposite','host','toward')])
    name[idx]=f'J{j}-M{m}'
    assert all(D(r[k])>0 for k in ('AX','IP','OP'))
    for im,tip,kd,kt in [(m,o,'d_m','t_m'),(h,u,'D_m','T_m')]:
        mm=members[im]; ends=[int(mm[key]) for key in ('first','second')]
        assert set(ends)=={j,tip},(idx,im,j,tip,ends)
        if im==m:assert ends[int(r['end'])-1]==j
        pr=props[integer(mm['prop'])]
        for key,nm in [(kd,'D_m'),(kt,'t_m')]:nearly(pr[nm],r[key],1e-12)
    x=xyz(o)-xyz(j);y=xyz(u)-xyz(j)
    angle=math.degrees(math.acos(np.clip(abs(x@y)/np.linalg.norm(x)/np.linalg.norm(y),0,1)))
    d,t,dc,tc=[D(r[k]) for k in ('d_m','t_m','D_m','T_m')]
    beta,tau,gamma=d/dc,t/tc,dc/(2*tc)
    for v,k in [(angle,'acute_deg'),(beta,'beta'),(tau,'tau')]:nearly(v,r[k])
    fail=[k for k,val,lo,hi in [('beta',beta,D('.2'),1),('tau',tau,D('.2'),1),('gamma',gamma,8,32),('angle',angle,20,90)] if not lo<=val<=hi]
    if fail:flag.add(idx)
    geom.append(dict(section=idx,end=name[idx],host_member=h,d_m=d,t_m=t,D_m=dc,T_m=tc,beta=float(beta),tau=float(tau),gamma=float(gamma),angle_deg=angle,outside_if_host_is_chord='+'.join(fail) or 'none_of_four',AX=r['AX'],IP=r['IP'],OP=r['OP']))
assert len({x['end'] for x in geom})==60
write('section_screen.csv',geom)
print('Sections',len(geom),'flagged',sorted(flag))
assert len(flag)==15 and flag.isdisjoint({18,46,52})



q=D('1.00121')
alpha=(D(108)/125).sqrt()
rho=5*alpha**4-4*alpha**5
assert D('.93')<rho<1

assert q*(1-(D(22)/(7*64))**2/2)>1
e=(q-1)/2
factor=[(q**4/rho),(q**4/rho),q**2]
print('q upper',q,'rho',float(rho),'factors',list(map(float,factor)))
laws=['air','cp','free']
results=[];yr={}; peaks={};logs=[]
for mode in ['T_D','T_I']:
    directory=b/'studies'/mode
    locations=read(directory/'locations.csv');recs=read(directory/'records.csv')
    fixed=read(directory/'fixed.csv')
    assert len(recs)==33 and len(locations)==len(fixed)==3840
    assert [int(r['slot']) for r in recs]==list(range(1,34))
    assert [int(r['group']) for r in recs]==[j//3+1 for j in range(33)]
    w=[D(r['weight'])for r in recs];assert all(w[3*i]==w[3*i+1]==w[3*i+2]>0 for i in range(11))
    nearly(sum(w),52560,1e-6)
    for j,r in enumerate(locations):
        assert int(r['position'])==int(fixed[j]['position'])==j+1 and int(r['section'])==j//64+1
        assert 'J'+r['joint']+'-M'+r['member']==name[j//64+1]
        nearly(r['theta_deg'],(j%64)*360/64)
    ids=np.array([j for j,r in enumerate(locations) if int(r['section']) in flag])
    assert len(ids)==len(flag)*64

    raw=[{} for _ in locations]; val=np.full((3840,33,3),np.nan)
    with blob(directory/'record_values.csv').open(encoding='utf-8-sig',newline='') as file:
        for r in csv.DictReader(file):
            i=int(r['position'])-1;j=int(r['slot'])-1
            assert 0<=i<3840 and 0<=j<33 and j not in raw[i]
            raw[i][j]=tuple(D(r[k]) for k in laws);val[i,j]=raw[i][j]
    assert np.isfinite(val).all() and (val>=0).all()
    weights=np.array(w,float)
    ys=np.einsum('ijk,j->ik',val,weights)
    expected=np.asarray([[float(r[k]) for k in laws]for r in fixed])
    diff=np.abs(ys-expected)
    assert np.allclose(ys,expected,rtol=1e-12,atol=1e-18)
    yr[mode]=ys;peaks[mode]=ys.argmax(axis=0)
    for l,law in enumerate(laws):
        p=peaks[mode][l]; subset=ys[ids,l]; h=ids[subset.argmax()]
        ref=val[p,:,l];assert min(ref)>0
        x=val[ids,:,l]; nxt=ids//64*64+(ids+1)%64;opp=ids//64*64+(ids+32)%64
        arcs=float(factor[l])*((1+float(e))*np.maximum(x,val[nxt,:,l])+float(e)*val[opp,:,l])
        result=dict(model=mode,law=law,grid_peak_end=name[p//64+1],grid_deg=locations[p]['theta_deg'],grid_peak=ys[p,l],max_flagged_end=name[h//64+1],flagged_deg=locations[h]['theta_deg'],max_flagged=subset.max(),equal_share_percent=100*subset.max()/ys[p,l],max_abs_error_grid=diff[:,l].max())
        for method,matrix in [('grid',x),('arc',arcs)]:
            def fn(t):return np.sum(((matrix-t*ref)*weights).reshape(-1,11,3).max(2),axis=1)
            lo,hi=0.,1.
            while fn(hi).max()>=0: hi*=2
            for z in range(54):
                mid=(lo+hi)*.5
                if fn(mid).max()<0:hi=mid
                else:lo=mid
            upper=D(math.ceil(hi*1e6))/D(10**6)
            worst=D('-Infinity')
            for n,i in enumerate(ids):
                terms=[]
                for j in range(33):
                    du=raw[i][j][l]
                    if method=='arc':
                        du=factor[l]*((1+e)*max(du,raw[nxt[n]][j][l])+e*raw[opp[n]][j][l])
                    terms.append(3*w[j]*(du-upper*raw[p][j][l]))
                gap=sum(max(terms[k:k+3])for k in range(0,33,3))
                if gap>worst:worst=gap;wpos=i
            assert worst<0,(mode,law,method,worst)
            result[method+'_share_upper_pct']=format(upper*100,'.4f')
            result[method+'_max_residual']=float(worst)
            result[method+'_where']=name[wpos//64+1]+' '+locations[wpos]['theta_deg']
        results.append(result)
        print(mode,law,result['grid_peak_end'],result['grid_deg'],float(ys[p,l]),round(result['equal_share_percent'],4),result['grid_share_upper_pct'],result['arc_share_upper_pct'])
write('damage_screen.csv',results)
loss=100*(1-yr['T_D'][peaks['T_I'][0],0]/yr['T_D'][peaks['T_D'][0],0])
assert round(loss,4)==74.0623
print('I to D loss %',loss)

assert np.array_equal(np.array([peaks['T_I'][0]//64+1,peaks['T_D'][0]//64+1]), [18,46])
assert all(D(r['arc_share_upper_pct'])<100 for r in results)

import itertools
f=b/'readings'/'frontier'
witness=read(f/'adverse.csv');cover=read(f/'cover.csv');spots=read(f/'sites.csv');front=read(f/'frontier.csv')
assert [int(s['scenario'])for s in witness]==[1,2,3,4,5,6]
for r in witness:
    weights=[D(r['share_'+str(i)])for i in range(1,34)]
    assert min(weights)>=-D('1e-12') and max(abs(sum(weights[j:j+3])-1) for j in range(0,33,3))<D('1e-11')
cols='first second third fourth fifth sixth'.split()
ordered=defaultdict(list)
for r in cover:ordered[int(r['section'])].append(r)
assert len(cover)==64512 and set(ordered)==set(range(1,61))
for sec,rs in ordered.items():
    w0=D(360)/(4096 if sec==52 else 1024)
    assert len(rs)*w0==360
    assert all(D(row['start_deg'])==k*w0 and D(row['width_deg'])==w0 for k,row in enumerate(rs))
Y=np.asarray([[float(r[k])for k in cols]for r in cover])
assert np.isfinite(Y).all()and np.min(Y)>=0
subset=np.array([int(r['section']) in flag for r in cover]);assert subset.sum()==15360
asc=[]
for j,k in enumerate(cols):
    asc.append(dict(scenario=j+1,used_for_four_point_exclusion=j<5,model=['I','D'][int(witness[j]['map'])-1],law=laws[int(witness[j]['law'])-1],n_arcs=int(subset.sum()),max_exported_cap=Y[subset,j].max()))
write('witness_check.csv',asc)
pairs={(int(r['first'])-1,int(r['second'])-1):D(r['upper'])for r in read(f/'overlap.csv')}
assert set(pairs)==set(itertools.combinations(range(6),2))
for (u,v),prev in pairs.items():nearly(np.minimum(Y[:,u],Y[:,v]).max(),prev,1e-14)
u4=max(v for (j,k),v in pairs.items()if k<5)
perf=read(f/'performance.csv')
eq=read(f/'proof.csv')
for s in perf:
    group=[D(r['lower']) for r in eq if (r['size'],r['law'])==(s['size'],s['law'])]
    assert len(group)==int(s['inequalities']) and min(group)==D(s['M31'])
    assert min(D(s[k])for k in ['M36','M31','M58'])==D(s['lower'])
l5=min(D(s['lower']) for s in perf if s['size']=='5')
assert u4==D(front[3]['upper'])<D('0.999')<D(front[4]['lower'])==l5
sites=[r for r in spots if r['size']=='5']
assert sorted(int(s['section'])for s in sites)==[18,46,52,52,52] and not {18,46,52}.intersection(flag)
assert D('0.998989')>=u4 and D('0.999373')<=l5

print('Four upper',u4,'five lower',l5)
