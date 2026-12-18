from collections import Counter
import json
import numpy as np
from fields import table, rowsave
from cylinders import axes, unit, norm, angle, level, local, R, radial, tube
from recover_shell import signed_strip
levels=np.r_[5,10,20,30,40,50,60,70,80,100,150]*.001
def margin(p,side,third,mode,kind):
    ez=axes(third);t=p@ez;r=norm(p-np.outer(t,ez))
    value=r-R(third,mode,kind==1)
    if third:value=np.maximum(value,-t)
    if kind==2:value-=(tube(side,mode)[1]+tube(third,mode)[1])/2
    return value
def continuous(t,mode,n):
    j=t['k'];h=R(j,mode);a=tube(j,mode)[1]/2
    r=t['at'];z=axes(j);p0=angle(j,r);m=t['m']
    d=np.linspace(0,t['b'],n+1)
    p1=(r@z)+m[0]*d;phi=p0+(m[1]/h)*d
    x=np.outer(p1,z);unit0=radial(j,phi);mid=x+h*unit0;top=x+(h+a)*unit0
    assert max(np.linalg.norm(mid[0]-t['at']),np.linalg.norm(mid[-1]-t['points'][1]))<1.e-10
    g=np.array([[min(margin(top if k==1 else mid,j,other,mode,k))for other in t['third']]for k in range(3)])
    speed=np.array([1,np.hypot(m[0],m[1]*(1+a/h)),1.])
    hi=g.min(axis=1);lo=hi-.5*t['b']/n*speed-2.e-12
    return lo,hi,np.array(t['third'])[g.argmin(axis=1)]
def limits(t,mode):
    tests=(levels,[0],[0]);i=256
    while i<=131072:
        lo,hi,ids=continuous(t,mode,i)
        if not any(any((lo[j]<l)&(hi[j]>=l) for l in levels0)for j,levels0 in enumerate(tests)):
            return [i,*lo,*hi,*ids]
        i*=2
    raise RuntimeError((lo,hi,ids))
def collect(output, subset, tags, n=1024):
    folder=output/subset
    folder.mkdir(parents=True, exist_ok=True)
    manifest=[];points=[];data=[];solved={}
    for tag in tags:
        d=output/'shell'/tag/('read_%d_interpolate_p1_s1'%n)
        meta=json.loads((d/'sections.json').read_text())
        model=meta['model'];mode=model['chord'];order=model['order'];assert mode=='upper'
        rows=table(d/'locations.csv');assert len(rows)==n*2
        C=table(d/'cuts_normal.csv');I=table(d/'interface_normal.csv')
        signs=np.load(d/'influence.npz')
        assert len(C)==len(I)==len(signs['unit'])
        count=Counter()
        for row in rows:
            state=row['point_state'];count[state]+=1
            if row['interpolation']!='ok' or state not in ['open','near_third']:continue
            if float(row['min_clearance']) < -1.e-6: continue
            j=int(row['id'])-1;assert j>=0
            host=int(row['parent']);arm=int(row['arm']);side=row['face']=='host';theta=float(row['theta_deg'])
            ix=(tag[0],int(row['point']),side)
            if ix not in solved:
                t=signed_strip(26,host,np.deg2rad(theta),side,model)
                assert abs(t['clearance']-float(row['min_clearance']))<1.e-10 and arm==t['k']
                signed=limits(t,mode)
                solved[ix]=[host,arm,signed,t['at'],t['clearance']]
            h,a,v,at,g=solved[ix]
            assert (h,a)==(host,arm) and abs(float(row['min_clearance'])-g)<1.e-9
            assert np.linalg.norm(at-[float(row[k])for k in 'xyz'])<1.e-10
            assert v[1]<=g+1.e-10
            assert (v[1]>=.02)==(state=='open')
            if v[3]>=0:assert v[2]>=-1.e-6
            points.append([len(data)+1,tag,int(row['point']),theta,row['face'],arm,host,float(row['t_mm']),state,j+1,g,*v,
                *at,float(row['a_m']),float(row['b_m'])])
            for block,key in [(C,'unit'),(I,'tp')]:
                r=block[j];assert int(r['id'])==j+1 and int(r['arm'])==arm
                assert np.allclose(list(map(float,list(r.values())[8:])),signs[key][j,:,0],rtol=1.e-12,atol=1.e-12)
            data.append([len(data)+1,*signs['tp'][j,:,0],*signs['unit'][j,:,0]])
        print(tag,len(points),count,flush=True)
        manifest.append([tag,n,meta['open'],count['open'],count['near_third'],sum(count.values())])
    rowsave(folder/'points.csv','index tag point theta_deg face arm parent t_mm state local_id original_m segments mid_lo outer_lo wall_lo mid_hi outer_hi wall_hi near_mid near_outer near_wall x y z first_m second_m',points)
    rowsave(folder/'coefficients.csv','index '+' '.join('v%d'%(k+1)for k in range(36)),data)
    rowsave(folder/'support.csv','tag N ok open near total',manifest)
def pair(output):
    focus=('h1','h2')
    p=output/'refinement'
    B=table(output/'clearance/points.csv')
    H=table(p/'points.csv')
    def ids(rows,code):
        par=[r for r in rows if r['tag']==code]
        idx={(r['point'],r['face'],r['arm'],r['parent']):r for r in par}
        assert len(idx)==len(par)>0
        return idx
    mapping=[];grade=[]
    for letter in 'abc':
        codes=[letter+'u'+q for q in ['12','09',*focus]]
        rows=[ids(B if j<2 else H,key)for j,key in enumerate(codes)]
        domain=set.intersection(*(set(u)for u in rows))
        for u,c in zip(rows,codes):grade.append([c,len(u),len(domain),len(u)-len(domain)])
        for a in sorted(domain,key=lambda v:(int(v[0]),v[1])):
            ps=[u[a]for u in rows]
            for tok in 'theta_deg t_mm x y z mid_lo outer_lo wall_lo first_m second_m'.split():
                assert np.ptp([float(t[tok])for t in ps])<1.e-9
            mapping.append([letter.upper(),a[0],ps[0]['theta_deg'],*a[1:],*[q['index']for q in ps]])
    rowsave(p/'paired.csv','order point deg face arm parent coarse nominal '+' '.join(focus),mapping)
    rowsave(p/'intersection.csv','tag all common omitted',grade)
