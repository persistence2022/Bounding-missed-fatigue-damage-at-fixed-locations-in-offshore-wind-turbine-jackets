import argparse, csv, json, math
from pathlib import Path
from collections import Counter

def load(path):
    with path.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f))
def verify(a,b,eps=1.e-12):
    if not math.isclose(float(a),float(b),rel_tol=eps,abs_tol=eps):raise ValueError((a,b))
def collect(workflow):
    geo=workflow/'figures/geometry'
    def get(key):return load(workflow/'results'/(key+'.csv'))
    def g(key):return load(geo/(key+'.csv'))
    raw=lambda key:json.loads((geo/(key+'.json')).read_text('utf-8-sig'))
    frames=raw('members')
    for key,n in [('jacket',63),('other',100),('joint',6)]:
        ids={int(k[0].split(' ')[0][1:])for k in frames[key]}
        assert len(ids)==n
        if key=='joint':assert ids=={3,6,23,26,33,36}
    env=load(workflow/'inputs/environment.csv')
    exposure=[(float(r['Uhub_ms']),float(r['probability']))for r in env]
    verify(sum(f for v,f in exposure),1)
    assert len(env)==11 and exposure[4][0]==12
    same=get('checks/source/formal/identity')
    pair=[[r for r in same if r['study']=='T_'+s]for s in ('D','I')]
    assert len(pair[0])==len(pair[1])==33
    for u,v in zip(*pair,strict=True):
        assert all(u[q]==v[q] for q in ('record','group','realization','weight','input_hash'))
        verify(u['weight'],52560*exposure[int(u['group'])-1][1]/3)
    assert Counter(int(q['group'])for q in pair[0])=={k:3 for k in range(1,12)}
    window=g('response_window')
    check=g('response_check')
    assert int(check[0]['position'])==2914
    series=[(float(r['time_s']),float(r['D58']),float(r['I58']))for r in window]
    assert len(series)==401
    for idx,(row,values)in enumerate(zip(window,series,strict=True)):
        verify(values[0],100+idx*.01)
        verify(values[1],float(row['K58'])+float(row['B58']))
        verify(row['reversed58'],(float(row['K58'])-float(row['B58']))*float(check[0]['gain']))
    loc=get('studies/T_D/locations')
    D,I=[[float(y['air'])for y in get('studies/T_'+s+'/fixed')]for s in ('D','I')]
    assert len(D)==len(I)==len(loc)==3840
    assert len({(r['member'],r['joint'])for r in loc})==60
    assert (D.index(max(D)),I.index(max(I)))==(2913,1151)
    loss=1-D[1151]/D[2913]
    assert max(D[17*64:18*64])==D[1151]
    pts=[]
    for idx,n,m,az in [(1152,6,36,354.375),(3319,22,31,303.75),(2914,14,58,185.625)]:
        entry=loc[idx-1];assert [int(entry[k])for k in ('position','joint','member')]==[idx,n,m]
        verify(az,entry['theta_deg'])
        pts.append(dict(member=m,joint=n,angle=az,static=I[idx-1],dynamic=D[idx-1]))
    ratio=[float(r['rival_over_reference'])for r in g('damage_ratios')if int(r['law'])==1]
    verify(ratio[0],D[3318]/D[2913])
    matched,=[r for r in get('mechanism/T/matched/decisions')if int(r['law'])==1 and int(r['branch'])==3]
    assert int(matched['reference'])==2914 and int(matched['matched'])==3319 and ratio[0]<1<ratio[-1]
    verify(matched['loss_matched'],1-ratio[0])
    samples=[(float(r['angle_deg']),float(r['M3']))for r in get('observation/fixed')]
    top=max(v for a,v in samples)
    tower=[(a,v/top)for a,v in samples]
    assert len(tower)==64 and all(float(a)==j*360/64 for j,(a,d)in enumerate(tower))
    candidates=get('readings/frontier/sites')
    covers=get('readings/frontier/frontier')
    layouts=[]
    for count,target in ((3,.99),(5,.999)):
        ub=float(covers[count-2]['upper']);lb=float(covers[count-1]['lower'])
        assert ub<target<lb
        verify(lb,min(float(q['lower'])for q in get('readings/frontier/performance')if int(q['size'])==count))
        angles={n:[float(q['angle_deg']) for q in candidates if int(q['section'])==s and int(q['size'])==count]for n,s in [(36,18),(31,52),(58,46)]}
        assert sum(len(t)for t in angles.values())==count
        layouts.append(dict(target=target,n=count,upper_with_one_less=ub,lower=lb,settings=angles))
    rounded=[(float(t['radius_deg']),int(t['points']),float(t['lower']))for t in get('readings/integer/retained')if int(t['plan'])in (2,3)]
    assert [r[:2]for r in rounded]==[(1.,6),(1.,5)] and min(r[-1]for r in rounded)>.999
    number=len(pair[0])*len(D)
    checked=[round(number*float(q['spectrum_pct'])/100)for q in g('counts')[:2]]
    assert [number,*checked]==[126720,33066,27885]
    for mode in ['D','I']:
        assert all(float(t['wrong'])==0 for t in get('studies/T_'+mode+'/audit'))


    knees=[0.,4.,6.]
    count=2*.5
    ref=[[2.,.5],[.5,2.]]
    avg=[math.fsum(row)*.5 for row in ref]
    assert avg==[1.25,1.25]
    spectra=[(k,count*2**3*min(2**2,k),avg[0]*2**3*min(2**2,k))for k in knees]
    assert spectra[1][1:]==(32.,40.)
    return dict(frames=frames,rotor=raw('turbine'),states=exposure,records=len(pair[0]),samples=series,
                sites=pts,loss=loss,ratios=[ratio[0],ratio[-1]],tower=tower,design=layouts,
                error_cases=rounded,counts=[number,*checked],mixture=spectra)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Keep input checks enabled')
    p=argparse.ArgumentParser()
    here=Path(__file__).resolve()
    base=here.parents[1] if here.parent.name=='figures' else here.parents[3]/'Data and Code/Main Figures/Workflow'
    p.add_argument('--workflow',type=Path,default=base)
    p.add_argument('--out',type=Path,default=Path(__file__).with_name('drawing.json'))
    opt=p.parse_args()
    data=collect(opt.workflow)
    opt.out.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False,indent=2)+'\n','utf-8',newline='\n')
    print('Rows',len(data['samples']),'loss',data['loss'],'minimum counts',[v['n']for v in data['design']])
