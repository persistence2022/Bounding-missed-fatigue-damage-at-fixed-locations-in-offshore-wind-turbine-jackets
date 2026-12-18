from pathlib import Path
from collections import Counter, defaultdict
from prove_sector import covers
from decimal import Decimal as D
from fractions import Fraction as F
from itertools import combinations
from math import fsum, isclose, pi
import csv
import json
import sys

root = Path(__file__).resolve().parent
def rows(name):
    with (root/name).open(encoding='utf-8-sig',newline='') as fid:
        yield from csv.DictReader(fid)

def close(a,b,rtol=5e-12,atol=0):
    if not isclose(a,b,rel_tol=rtol,abs_tol=atol):
        raise ArithmeticError((a,b,rtol,atol))

def annual():
    params=json.loads((root/'parameters.json').read_text(encoding='utf8'))
    assert params['year_blocks']==365*24*6 and params['retained_intervals']==60000
    jobs=list(rows('inputs/jobs.csv'))
    s=[r for r in jobs if r['series']=='aligned']
    assert len(jobs)==56 and len(s)==33 and len({(v['wind_seed'],v['wave_seed'])for v in jobs})==33
    assert all(float(r['annual_blocks'])==0 for r in jobs if r['series']!='aligned')
    weights={r['record']:float(r['annual_blocks'])for r in s}
    climate=list(rows('inputs/environment.csv'))
    for i,v in enumerate(climate,1):
        w=[weights[x['record']]for x in s if int(x['group'])==i]
        assert len(w)==3 and max(w)==min(w)
        close(fsum(w),params['year_blocks']*float(v['probability']))
    close(fsum(weights.values()),52560)
    prefix='results/synchronous/T/'
    t=0.07
    axial=3*max(1,t/.016)**.25/(1e6*pi*t*(1.10-t))
    close(axial,float(next(rows('results/synchronous/section_matrix.csv'))['eff_Fz']))
    laws=['air','cp','free']
    a,b,c=[10**(-v) for v in params['intercepts']]
    e=10**(-params['low_range_intercept'])
    allrecords={(int(r['slot']),int(r['path']),int(r['point'])):r for r in rows(prefix+'record_damage.csv')}
    n=0
    parts=defaultdict(list)
    for rec in rows(prefix+'records.csv'):
        w=weights[rec['record']]
        close(w,float(rec['weight']))
        slot=int(rec['slot'])
        totals=defaultdict(list)
        for r in rows(prefix+'cycles/'+rec['series']+'_'+rec['record']+'.csv'):
            n+=1
            u=float(r['range_MPa'])
            v=float(r['count'])
            assert v in (0.5,1.0) and u>0
            j=int(r['path'])
            p=int(r['point'])
            for law,f in enumerate([min(e*u**5,a*u**3),min(e*u**5,b*u**3),c*u**3],1):
                close(v*f,float(r[laws[law-1]]))
                totals[j,p,law].append(v*f)
        assert len(totals)==48
        for (j,p,law),terms in totals.items():
            s=fsum(terms)
            close(s,float(allrecords[slot,j,p][laws[law-1]]))
            parts[j,p,law].append(s*w)
    target={(int(r['path']),int(r['point']),int(r['law'])):float(r['direct']) for r in rows(prefix+'annual.csv')}
    assert len(target)==len(parts)==48 and n==736341 and len(allrecords)==528
    out=[]
    for k in sorted(parts):
        value=fsum(parts[k])
        assert len(parts[k])==33
        close(value,target[k])
        out.append([*k,value,target[k],abs(value-target[k])/target[k]])
    assert all(max(range(1,9),key=lambda p:target[j,p,l])==4 for j in (1,2) for l in (1,2,3))
    return dict(cycle_rows=n,axial_MPa_per_N=axial,counts=len(out),max_relative=max(r[-1]for r in out),air_P4=[target[j,4,1]for j in (1,2)],totals=out)

def histories():
    s=list(rows('results/theory/order/histories.csv'))
    x=[[tuple(int(2*float(v[k]))for k in ['axial','bending'])for v in s if int(v['case_id'])==j]for j in (1,2)]
    def corr(u):
        return [sum(u[i][a]*u[i+k][b] for i in range(len(u)-k)) for k in range(len(u)) for a in range(2) for b in range(2)]
    assert corr(x[0])==corr(x[1]) and x[0]!=x[1]
    for hold in range(1,18):
        h=[[a for a in u for t in range(hold)]for u in x]
        for w in range(1,hold+2):
            a,b=[Counter(tuple(u[i:i+w])for i in range(len(u)-w+1)) for u in h]
            assert a==b
    loss=[]
    for v in rows('results/theory/order/loss.csv'):
        z=int(v['squared_knee'])
        def f(r):
            return r**3*min(r*r,z)
        den=3*f(3)+f(6)//2
        diff=2*(f(3)-f(2)-f(1))
        q=F(diff,den)
        close(float(q),float(v['deterministic']))
        close(float(q/2),float(v['randomized']))
        loss.append(str(q))
    assert loss==['4/21','25/126','20/81','140/1539']
    pulses=list(rows('inputs/ring_pulses.csv'))
    count=sum(int(u['count']) for u in pulses)
    assert count==34487
    value=F(0)
    for u in pulses:
        x,y,z=[F(u[k])for k in ('A','C','S')]
        assert x>=0 and x*x>=y*y+z*z
        r=x+y
        value+=int(u['count'])*r**5/(1+r*r)
    assert value==F(3378909529,26658125)
    rational=list(rows('results/theory/ring/continuous_rivals.csv'))
    assert all(F(v['lower_gap'])>0 for v in rational)
    assert Counter(v['comparison']for v in rational)==dict(sharp=4,power=37,outer=61)
    proof=covers()
    assert [proof['grid_rivals'][k]['tiles']for k in ('sharp','power','outer')]==[6,54,61]
    data=[[int(v['n'+str(i)])for i in range(1,5)]for v in rows('results/theory/integer.csv')]
    def score(row,k):
        return sum(n*i**3*min(i*i,k*k)for i,n in enumerate(row,1))
    baseline=data[-1]
    assert baseline==[27721,2521,449,136]
    h=data[4]
    for j,row in enumerate(data[:5]):
        for k in range(1,5):
            assert score(row,k)-score(baseline,k)==7560*(2 if j==4 else 7 if j==k-1 else -1)
    poly=[]
    for row in data[:4]:
        out=[0]*4
        for i in range(1,5):
            p=[i**5*(h[i-1]-row[i-1])]
            for j in range(1,5):
                if i==j:
                    continue
                p=[x+j*j*y for x,y in zip([0]+p,p+[0])]
            out=[a+b for a,b in zip(out,p)]
        assert all(n%7560==0 for n in out)
        poly.append([n//7560 for n in out])
    assert poly==[[-2880,-68,55,3],[1728,-292,23,3],[1728,636,-9,3],[1728,700,47,-5]]
    def smooth(row,t):
        return sum(n*F((t+1)*r**5,t+r*r)for r,n in enumerate(row,1))
    hidden=1-max(smooth(u,9)for u in data[:4])/smooth(h,9)
    assert round(100*float(hidden),4)==1.8402
    return dict(loss=loss,pulses=count,sector=proof,at_zero=str(value),powers_in_ascending_order=poly,hidden_loss=str(hidden))

def field_checks():
    out={}
    for p in sorted((root/'results/studies').glob('*/crosscheck/four_point.csv')):
        allstats=list(rows(p))
        control=[v for v in allstats if v['stat'] in ('third','fifth','air','cp','free','max_range','variation')]
        assert 10*len(control)==7*len(allstats)
        m=sum(int(v['positions'])for v in control)
        rel=max(float(v['relative_max'])for v in control)
        assert rel<1e-7
        out[p.parents[1].name]=[m,rel]
    total=sum(x[0]for x in out.values())
    assert len(out)==9 and total==3945984
    return dict(comparisons=total,sets=out,maximum=max(v[1]for v in out.values()))

def coverage():
    fr=list(rows('results/readings/frontier/frontier.csv'))
    assert float(fr[3]['upper'])<.999<float(fr[4]['lower'])
    it='results/readings/integer/'
    necessary=list(rows(it+'necessary.csv'))
    assert len(necessary)==7 and all(max(float(v[k])for k in ['other_cap','exterior_cap'])<.999 for v in necessary)
    for a,b in combinations(necessary[:5],2):
        if a['section']==b['section']:
            assert float(a['upper_deg'])<float(b['lower_deg'])
    caps=list(rows(it+'endcaps.csv'))
    assert all(max(float(v[k])for k in ['clipped_cap','other_cap','outside_cap'])<.999 for v in caps)
    a=D(caps[0]['stop_deg']).quantize(D('0.001'))
    b=D(caps[1]['start_deg']).quantize(D('0.001'))
    assert a==D('355.555') and b==D('357.625')
    limits=[]
    for d in map(D,['0','0.440','0.445','0.500','0.610','0.625','1','1.025','1.035']):
        lo,hi=a+d,b-d
        ints=[j for j in range(360)if lo<j<hi]
        limits.append([str(d),str(lo),str(hi),lo<hi,ints])
    assert limits[3][4]==[357] and not limits[5][4] and not limits[6][4] and not limits[-1][3]
    plans=list(rows(it+'retained.csv'))
    sites=list(rows(it+'sites.csv'))
    for p in plans:
        a=[v for v in sites if v['plan']==p['plan']]
        assert len(a)==int(p['points']) and float(p['lower'])>=.999
        for k in ['air','cp','free']:
            assert float(p[k])>=float(p['lower'])
    assert [int(v['points'])for v in plans if float(v['radius_deg'])==1]==[6,5]
    assert all(float(v['centre_deg']).is_integer() for v in sites if v['plan']=='2')
    return dict(intervals=limits,guarantees=[float(v['lower'])for v in plans])

def exposures():
    out=[]
    for law in (1,2,3):
        for r in rows('results/resampling/law_%d/intervals.csv'%law):
            total=int(r['total'])
            assert total==3**33
            i,j,k=[int(r[t])for t in ['M36','M31','unclassified']]
            assert i+j+k==total
            close(i/total,float(r['M36_lower']))
            close((i+k)/total,float(r['M36_upper']))
            out.append([law,r['grid'],r['depth'],i,j,k,total])
    return dict(static=out)

def junction():
    p='results/local/exchange/radius/'
    groups=list(rows(p+'minimal.csv'))
    table=list(rows(p+'thresholds.csv'))
    assert len(groups)==1969 and all(int(r['subset']).bit_count()==int(r['states'])==2 for r in groups)
    assert len(table)==8640
    for r in table:
        close(float(r['lower']),float(r['upper']),atol=1e-12)
        close(float(r['lower']),float(r['pairs']),atol=1e-12)
    assert len({(r['condition'],r['level'],r['mask'])for r in table})==len(table)
    return dict(pairs=len(groups),combinations=len(table))

def observed():
    t='results/reference_tests/'
    model=list(rows(t+'estimates.csv'))
    raw=list(rows(t+'profiles.csv'))
    assert len(model)==69 and len(raw)==4*len(model)
    for v in model:
        q=[r for r in raw if r['model']==v['model']]
        assert len(q)==4 and all(float(r['measured'])*float(r['prediction'])>0 for r in q)
        measured=[abs(float(r['measured']))for r in q]
        pred=[abs(float(r['prediction']))for r in q]
        i=measured.index(max(measured))
        assert i==pred.index(max(pred))
        ratios=[x/y for x,y in zip(pred,measured)]
        a,b=min(ratios),max(ratios)
        close((b-a)/(b+a),float(v['min_max']))
        close(2/(a+b),float(v['best_scale']))
    means=[]
    data=list(rows('results/observation/influence/profile.csv'))
    for power in ['3','5']:
        for rule in ['1','2','3']:
            r=[x for x in data if x['order']==power and x['rule']==rule]
            assert len(r)==32
            angle=float(max(r,key=lambda x:float(x['relative']))['angle'])
            assert angle==(95.625 if rule=='2' else 90)
            means.append([int(power),int(rule),angle])
    return dict(models=len(model),angles=means,minimum_linear_error=min(float(u['min_max'])for u in model if u['group']=='2'))

def nested():
    d=list(rows('results/mapping/priority/robust.csv'))
    assert len(d)==len(set(v['start']for v in d))==28
    for r in d:
        g=float(r['gap'])
        close(g/(2-g),float(r['radius']))
        close(g,min(float(r['coarse_gap']),float(r['fine_gap'])))
    minimum=[min(float(r[c])for r in d)for c in ('gap','increase_lo','radius')]
    assert all(x>=y for x,y in zip(minimum,[.002287,.287844,.001145]))
    return dict(starts=len(d),gap=minimum[0],increase=minimum[1],radius=minimum[2])

if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Enable assertions')
    result={}
    for check in [histories,field_checks,coverage,exposures,junction,observed,nested,annual]:
        result[check.__name__]=check()
        print(check.__name__, 'passed')
    if len(sys.argv)>1:
        with Path(sys.argv[1]).open('x',encoding='utf8') as f:
            json.dump(result,f,indent=2,allow_nan=False)
            f.write('\n')
