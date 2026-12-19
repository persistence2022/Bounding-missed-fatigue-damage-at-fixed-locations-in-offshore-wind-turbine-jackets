from pathlib import Path
import argparse, collections, csv, hashlib, itertools, json, math, tempfile
import numpy as np

if not __debug__:
    raise RuntimeError('Enable assertions')
C=Path(__file__).resolve().parent
V=C/'results'
pa=argparse.ArgumentParser(description='Check reported values directly against unrounded outputs.')
pa.add_argument('--out',type=Path)
args=pa.parse_args()
trace=Path(tempfile.mkdtemp(prefix='quantities_')) if args.out is None else args.out.resolve()
trace.mkdir(exist_ok=True,parents=True)
if any(trace.iterdir()):
    raise ValueError('Please select an empty output folder.')

def obj(f):
    return json.loads(f.read_text(encoding='utf-8-sig'))
def rows(f):
    with f.open(encoding='utf-8-sig',newline='') as stream:
        return list(csv.DictReader(stream))
def sha(f):
    with f.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()
def save(f,cols,values):
    with f.open('x',encoding='utf-8-sig',newline='') as stream:
        out=csv.writer(stream)
        out.writerow(cols.split())
        out.writerows(values)

claims=['LOADS', 'FIXED', 'BRACE', 'DISCRETE', 'ORDER', 'MIXTURE', 'GEOMETRY', 'COUNT', 'FAMILY', 'TRANSFER', 'ENDLOSS', 'REFLECT', 'SWITCH', 'MASS', 'TIES', 'REFINE', 'GAP', 'PRIORITY', 'ORIGIN', 'LEADS', 'CONTINUUM', 'BUDGET', 'SETTING', 'SCALE', 'SHELL', 'ACCESS', 'CUTS', 'MAGNITUDE', 'FIELD']
table=[];H={};active=collections.defaultdict(set)
def num(x):return float(x)
def filt(data,**kw):return [r for r in data if all(r[k]==str(v)for k,v in kw.items())]
def one(data,**kw):
 q=filt(data,**kw);assert len(q)==1,(tag,len(q),kw);return q[0]
def use(k,**kw):
 active[tag].add(k);p=V/(k+'.csv');H[k]=H[k] if k in H else sha(p)
 return filt(rows(p),**kw)
def sortedby(data,key):return sorted(data,key=lambda x:num(x[key]))
def vec(data,key):return [num(x[key])for x in data]
def vals(data,key):return [int(x[key])for x in data]
def rng(q):return [min(q),max(q)]
def record(label,rule,value,expected=None,places=4,strict=0,kind='nearest'):

 raw=float(value)
 assert math.isfinite(raw)
 got=f"{raw:.{places}f}"
 if expected is None:
    target=got
    kind='derived'
 else:
    target=f"{expected:.{places}f}"
    tol=max(1e-13,math.ulp(raw)*5)
    if strict:
        assert strict*(raw-expected)>=-tol and abs(raw-expected)<10**(-places)+tol,(tag,label,value,expected,strict)
        kind='lower' if strict>0 else 'upper'
    else:assert got==target,(tag,label,value,expected)
 table.append([tag,label,rule,format(raw,'.17g'),target,kind])
def add(label,rule,value,expected,places=4,strict=0):
 targets=expected if isinstance(expected,(tuple,list))else [expected]
 data=value if isinstance(value,(tuple,list))else [value]
 bounds=strict if isinstance(strict,(tuple,list))else [strict for x in data]
 for j,(v,exp,di)in enumerate(zip(data,targets,bounds,strict=True)):record(label+(f' ({j+1})'if len(data)>1 else ''),rule,v,exp,places,di)
def count(label,rule,value,expected):add(label,rule,value,expected,0)
def peak_width(r):return (num(r['upper'])/num(r['lower'])-1)*100
def relation(k):return 'results/'+k+'.csv'
tag='LOADS'
p=obj(C/'parameters.json')
allruns=use('checks/production/batch/solver');src=use('checks/source/formal/identity')
series=collections.Counter(z['series']for z in allruns)
assert len({(r['series'],r['record'])for r in allruns})==len(allruns)==56
assert len(set(x['output_sha']for x in allruns))==56
assert all(int(t['samples'])==p['skip_samples']+p['retained_intervals']+1 for t in allruns)
count('T, W, N','unique series and record',[series['aligned'],series['oblique'],len(allruns)-series['aligned']-series['oblique']],[33,11,12])
count('duration s, drop s, samples retained','sample interval applied to intervals',[p['sample_s']*(int(allruns[0]['samples'])-1),p['skip_samples']*p['sample_s'],int(allruns[0]['samples'])-p['skip_samples']],[700,100,60001])
for study in ['T_D','T_I','R_D','R_I','W_D','W_I']:
 rr=filt(src,study=study)
 assert set(collections.Counter(t['group'] for t in rr).values())==({3}if study.startswith('T')else {1})
 assert math.isclose(sum(vec(rr,'weight')),52560,rel_tol=1e-13) and p['year_blocks']==52560
tag='FIXED'
for t,goal in zip('DI',[[3.7558,5.7406],[22.3668,23.8176]]):
 x=use('studies/T_'+t+'/fixed_vs_moving')
 data=[100*(num(v['by_record'])/num(v['fixed'])-1)for v in x if int(v['law'])>=3]
 assert len(data)==3
 add(t+' maximum before annualization %','laws 3,4,5 by_record/fixed minus one. Minimum, maximum',rng(data),goal)
tag='BRACE'
x=use('synchronous/T/annual',path=2,point=4);assert set(vec(x,'angle_deg'))=={135.}
add('P4 damage','path 2, point 4, air, CP, free',vec(sortedby(x,'law'),'weighted_cycles'),[.6136,.9912,2.0956])
z=one(use('angles/T/M26'),path=2,law=1)
add('M26 air missed %','1 - P4 / endpoint of the M26 maximum bracket',[100*(1-num(z['P4'])/num(z[s])) for s in ['lower','upper']],[6.3378,6.3525],4,[1,-1])
tag='DISCRETE'
t=use('resolution/D_global',scope=2)+use('resolution/I_global',scope=2)
assert len(t)==90 and all(v['base_position']==v['alternative_position']for v in t)
add('annual difference %','scope 2, max absolute alternative_peak/base_peak minus one',max(abs(num(v['alternative_peak'])/num(v['base_peak'])-1)*100 for v in t),.9615,4,-1)
add('dynamic record difference %','D sections, scope 1, maximum absolute ratio change',max(abs(r-1)*100 for r in vec(use('resolution/D_sections',scope=1),'ratio')),34.3758)
z=one(use('synchronous/T/time_association'),path=2,scope=0,mask=2,law=1)
add('annual warning overlap %','D air at peak, records then event endpoints',[100*num(z[k])for k in ['mass_affected_records','endpoint']],[94.5127,40.4938])
tag='ORDER'
x=use('theory/order/histories')
assert len(x)==34 and len(set(t['case_id']for t in x))==2
def times(case):
 s=sortedby(filt(x,case_id=case),'step')
 return np.array([[num(r[k])for k in ['axial','bending']]for r in s])
a,b=times(1),times(2)
assert sorted(map(tuple,a))==sorted(map(tuple,b))and all(np.array_equal(a[:17-lag].T@a[lag:],b[:17-lag].T@b[lag:])for lag in range(17))
r=one(use('theory/order/loss'),id=1)
count('cost before and after reversal','first pair of cubic costs',[num(r['correct']),num(r['opposite'])],[189,153])
add('one decision %','1 - opposite / correct',100*(1-num(r['opposite'])/num(r['correct'])),19.0476)
tag='MIXTURE'
x=use('theory/ring/histories')
cnt=collections.Counter(tuple(v[k]for k in ['axial','cosine','sine'])for v in x[1::2])
assert all(not any(num(v[k])for k in ['axial','cosine','sine']) for v in x[::2])
count('pulse groups and pulses','nonzero return pulses at odd indices',[len(cnt),sum(cnt.values())],[6,34487])
x=use('theory/ring/direct')
assert len(x)==64
add('miss on the grid %','1 - highest smooth value among sharp contacts / unrestricted maximum',100*(1-max(vec(filt(x,sharp_contact=1),'smooth'))/max(vec(x,'smooth'))),7.0099)
add('miss on the circle %','minimum relative gap of outer rivals',100*min(vec(use('theory/ring/continuous_rivals',comparison='outer'),'decimal_gap')),6.95,2,1)
tag='GEOMETRY'
t=use('space/full/sections');xx=use('space/X/sections')
assert len(t)==61 and len(xx)==128

count('three and four legs','count grid_state -1 among singleton ends',[len(filt(a,grid_state=-1,size=1))for a in (t,xx)],[18,48])
u=math.sqrt(108/125);theta=5*u**4/(1+4*u**5)
assert all(abs(num(v['threshold'])-theta)<2e-15 for v in [*t,*xx])
add('sharp knee','5a^4/(1+4a^5)',theta,.9886002686,10)
count('setup cost recovered','X combined, first and repeat, first_faster',vals(sortedby(use('cost_checks/metrics',study='X',name='combined'),'batch'),'first_faster'),[3,1])
tag='COUNT'
counts=[];extra=[];timings=[]
for t in ['T_D','T_I']:
 x=use('studies/'+t+'/screen_cost');a=one(x,method=3);b=one(x,method=2)
 assert int(a['full'])==int(a['positions'])*int(a['records'])==126720
 assert int(a['queries'])==int(a['queried_sites'])*33
 counts.append(int(a['queries']));extra.append(int(b['queries'])-int(a['queries']))
 for w in use('studies/'+t+'/audit'):assert int(w['wrong'])==0
for i in (1,2):
 for s in ('T_D','T_I'):
    v=one(use('cost_checks/metrics'),batch=i,study=s,name='shape')
    timings.append(num(v['direct_s'])/num(v['median_s']))
count('needed counts and extra reductions','query totals then difference from mixture, D then I',counts+extra,[33066,27885,4950,7194])
add('timing','direct_s / median_s, method shape, batches 1 and 2, D then I',timings,[3.0428,3.5118,3.5449,3.8486])
tag='FAMILY'
z=use('checks/membership/summary')
count('entries, strict, displaced floating leaders','sum grid, strict, outside_exact_top',[sum(vals(z,k))for k in ('grid','strict','outside_exact_top')],[31232,219,8])
count('T strict D and I','strict points at stored grid',[int(one(z,study='T_'+k)['strict'])for k in 'DI'],[30,54])
for k,y in zip('DI',[9,15]):
 t=one(use('studies/T_'+k+'/budget/summary'),scenario=1)
 assert abs(num(t['threshold'])-.99)<1e-10 and t['lower_size']==t['upper_size']
 count('T '+k+' minimum membership set','unrestricted, at 0.99',int(t['upper_size']),y)
u=use('studies/R_D/product/status')
count('R07 D strict','shared sharp, shared concave, independent',[len(filt(u,sharp=1)),sum(y>0 for y in vals(u,'product')),int(one(z,study='R_D')['strict'])],[20,21,25])
tag='TRANSFER'
add('R08 + R09 minimum %','pool list 5, guaranteed, D then I',[100*num(one(use('holdout/pool_'+k+'/summary'),list=5)['guaranteed'])for k in 'DI'],[98.0595,94.2739])
z=use('augmentation/design/summary',level=1)
count('additional pinned points','level 1, decisions 2 and 7, minimum minus original',[int(r['minimum'])-int(r['original'])for r in [one(z,decision=2),one(z,decision=7)]],[3,1])
tag='ENDLOSS'
s=[use('studies/T_'+t+'/fixed')for t in 'DI']
assert len(s[0])==len(s[1])==3840 and vals(s[0],'position')==vals(s[1],'position')
lost=[]
for field in ('air','cp','free'):
 d,i=[np.array(vec(q,field))for q in s]
 assert (i==i.max()).sum()==1 and (d==d.max()).sum()==1
 lost.append((1-d[np.argmax(i)]/d.max())*100)
add('miss under D %','air, CP, free, full 64-angle fields and direct maximization',lost,[74.0623,73.8371,43.9317])
x=use('mapping/T/transfer',law=1,reference=2)
add('ablation %','air loss for nominal, component factors and full thickness',[100*num(one(x,option=i)['loss'])for i in (1,3,4)],[.0994,74.0593,74.0623])
assert num(one(x,option=4)['angle_loss'])==0
tag='CONTINUUM'
z=[(s,k,r)for s in 'TRW'for k in 'DI'for r in use('studies/'+s+'_'+k+'/continuous/ring')]
u=[(s,r)for s in 'TRW'for r in use('angles/'+s+'/M26')]
assert len(z)==len(u)==18 and all(t['possible_sections']=='1'for s,k,t in z)
i=max(z,key=lambda t:peak_width(t[-1]));j=max(u,key=lambda t:peak_width(t[-1]))
assert (i[0],i[1],i[-1]['law'])==('R','I','2')and(j[0],j[-1]['path'],j[-1]['law'])==('W','2','1')
add('angular gap %','max across 18 cells of 100 (upper / lower - 1), jacket and M26',[peak_width(a[-1])for a in [i,j]],[.0416,.0463])
add('endpoints','jacket R I CP and M26 W D air',[num(t[-1][k])for t in (i,j)for k in ('lower','upper')],[3.1335,3.1348,.7282,.7286])


tag='REFLECT'
add('projected residual %','mode 2, relative_minimum',100*num(one(use('projection/T/global'),mode=2)['relative_minimum']),13.5943)
t=one(use('mechanism/T/matched/decisions'),law=1,branch=3)
assert t['reference']=='2914'and t['matched']=='3319'
x=one(use('mechanism/T/spectrum/contrast'),source=3,law=1,branch=3)
assert (x['reference'],x['rival'])==('2914','3319')
v=[num(x[k])for k in ['ratio_D','ratio_comparison','variation','shape','knee']]
assert v[0]<1<v[1] and math.log(v[0])+v[2]+v[3]>0 and abs(math.log(v[1]/v[0])-sum(v[2:]))<1e-10
add('D and equalized reflection, air','contrast of 3319 with 2914, ratios followed by logarithmic terms',v,[.5428,1.1083,.49,.2089,.015])
tag='SWITCH'
s=use('resampling/state/switch',status=1)
z=[filt(s,law=l)for l in range(1,4)]
count('single-state shifts','count status 1 per curve',[len(a)for a in z],[7,1,7])
assert all(num(sortedby(q,'rho_upper')[0]['wind_m_s'])==6 for q in z)
x=use('mapping/azimuth/256/bounds')

add('empty interval of attainable loss %','maximum upper endpoint at section 52, minimum lower endpoint at 18',[max(vec(filt(x,section=52),'loss_upper'))*100,min(vec(filt(x,section=18),'loss_lower'))*100],[53.7749,67.1082],4,[-1,1])
tag='MASS'
bounds=[]
for l in range(1,4):
 x=use(f'resampling/law_{l}/intervals')
 bounds.append(100*(max(vec(filt(x,grid=0),'M36_lower'))-min(vec(filt(x,grid=64),'M36_upper'))))
add('strict probability gain, percentage points','largest continuous lower bound minus smallest 64-angle upper bound',bounds,[1.4495,.6141,1.5112],4,1)
u=use('pairs/T_D_from_T_I/bootstrap')
for r in use('mechanism/T/direction/rare'):
 v=filt(u,law=r['law'])
 assert len(v)==20000 and len(set(t['draw']for t in v))==20000
 assert {r['reference']}=={t['reference_position']for t in v}
 n=int(r['switches']);total=int(r['total']);assert n>0 and total==3**33 and n+int(r['retained'])+int(r['uncertain'])==total
 assert 0<num(r['lower'])<=num(r['upper']) and math.isclose(n/total,num(r['lower']))
 record('dynamic alternative mass '+r['law'],'switches / total',n/total,places=12)
tag='TIES'
add('jump in percentage points','minimum over curves along the prescribed allocation',min(vec(use('mapping/azimuth/256/segment/switch'),'jump_min'))*100,29.6806,4,1)
tag='REFINE'
z=one(use('mapping/nested/pieces'),law=1,grid=32,offset=0,part=2)
assert z['end_before']=='52'and z['end_after']=='18'
add('interior endpoints','zero start, law 1, grid 32, part 2',[num(z[s])for s in ['left','right']],[.45942049,.46533540],8,[-1,1])
for name,scale,exp in [('static',10000,[4.0637,24.3136]),('change',100,[29.9929,30.0443])]:
 add(name,'basis points for static, percentage points for change',[num(z[name+'_'+s])*scale for s in ['lo','hi']],exp,4,[1,-1])
tag='GAP'
x=use('mapping/allshares/cases')
count('joint feasibility','all, no, strict, tied only',[len(x)]+[len(filt(x,status=i))for i in (0,1,2)],[2175,726,1173,276])
x=use('mapping/allshares/extrema')
add('separated increments, percentage points','minimum switch lower bound, maximum other upper bound',[100*num(one(x,switch=1)['lower']),100*num(one(x,switch=0)['upper'])],[22.5853,5.6981],4,[1,-1])
tag='PRIORITY'
a=use('mapping/priority/grids');b=filt(a,arbitrary=1);c=filt(a,arbitrary=0)
indices=lambda e:{tuple(r[k]for k in ('law','grid','offset'))for r in e}
assert len(b)==len(c)==len(indices(c))==168 and indices(b)==indices(c)
count('bidirectional changes','both end changes arbitrary, fixed, both signs fixed',[len(filt(y,leave=1,enter=1))for y in (b,c)]+[len(filt(c,increase=1,decrease=1))],[102,18,142])
tag='ORIGIN'
r=use('mapping/priority/origins',arbitrary=0)
assert set(vals(r,'start'))==set(range(32))and len(r)==32
i,j=sortedby(r,'increase_lo')[:2]
assert int(i['start'])==31 and int(j['start'])==28 and num(i['increase_hi'])<num(j['increase_lo'])
add('origin 31, percentage points','fixed order, upper and lower on worst step',[100*num(i[s])for s in ['increase_lo','increase_hi']],[1.084,1.0841],4,[1,-1])
add('next lower bound','origin 28',num(j['increase_lo'])*100,1.0873,4,1)
x=use('mapping/priority/paired',grid=64)
assert set(vals(x,'start'))=={15,31} and len(set(v['id256']for v in x))==1
add('common final loss %','same fine position, paired exposures',[min(vec(x,'loss_lo'))*100,max(vec(x,'loss_hi'))*100],[38.1450,38.1467],4,[1,-1])
tag='LEADS'
x=use('mapping/priority/robust')
assert len(x)==28 and set(vals(x,'start'))==set(range(28))
for t in x:
 w=np.array([num(t['w'+str(i+1)])for i in range(33)]).reshape(11,3)
 assert w.min()>=-1e-10 and np.max(abs(w.sum(1)-1))<1e-8
add('lower bounds on common lead and loss increase','minimum gap in percent and increment in percentage points over 28 starts',[min(vec(x,s))*100 for s in ('gap','increase_lo')],[.2287,28.7844],4,1)
x=use('mapping/priority/index_error',no_exit=1)
for radius,allowed in enumerate([set(range(28,32)),{29,30},set()]):
 assert set(vals(filt(x,radius=radius),'start'))==allowed


tag='BUDGET'
x=use('readings/frontier/frontier')
z=use('readings/design_1024/minimum',map=3)
assert all(r['lower_size']==r['guaranteed_size']=='3'for r in z)
assert num(one(x,points=2)['upper'])<.99<=num(one(x,points=3)['lower']) and num(one(x,points=4)['upper'])<.999<=num(one(x,points=5)['lower'])
add('shared retained %','3 points, lower bound',num(one(x,points=3)['lower'])*100,99.6107,4,1)
add('lower and upper limits on loss in basis points','1 - 4-point upper, 1 - 5-point lower',[(1-num(one(x,points=u)[k]))*10000 for u,k in [(4,'upper'),(5,'lower')]],[10.1157,6.2634],4,[1,-1])
overlap=[r for r in use('readings/frontier/overlap')if int(r['first'])<=5 and int(r['second'])<=5]
assert {tuple([int(t['first']),int(t['second'])])for t in overlap}==set(itertools.combinations(range(1,6),2))and max(vec(overlap,'upper'))<.999
tag='SETTING'
x=use('readings/precision/coverage',radius_deg=.5,law=2)
z=use('readings/integer/summary')
a=one(z,plan=1,law=2)
add('CP setting loss in basis points','original upper loss, nearest integer lower loss, revised upper loss',[(1-num(t[k]))*1e4 for t,k in [(one(x,design=1),'lower'),(one(x,design=2),'upper'),(a,'floor')]],[9.9367,10.5431,9.7970],4,[-1,1,-1])
q=use('readings/integer/sites')
add('radius for original centre test, degrees','CP design 1',num(one(x,design=1)['radius_deg']),.5,1)
add('one-tenth degree centre','plan 3 M36 at independent radius 1',num(one(q,plan=3,section=18)['centre_deg']),356.6,1)
for plan,n,required in [(1,5,[357]),(2,6,[356,357]),(3,5,[356.6])]:
 d=filt(q,plan=plan)
 assert len(d)==n and np.allclose(sorted(vec(filt(d,section=18),'centre_deg')),required,rtol=0,atol=1e-9)
 assert len(filt(z,plan=plan))==3 and min(vec(filt(z,plan=plan),'floor'))>=.999
 assert max(vec(d,'radius_deg'))==(.5 if plan==1 else 1)
 count('plan '+str(plan),'number of sites above the threshold in all curves',len(d),n)
s=use('readings/integer/necessary',section=18)
lo=max(vec(s,'lower_deg'))+1;hi=min(vec(s,'upper_deg'))-1
assert lo<=356.6<=hi and math.ceil(lo)>math.floor(hi)
tag='SCALE'
y=use('readings/design_1024/challenge/year',grid=1024,series=3)
ss=use('readings/design_1024/challenge/states',grid=1024,series=3)
vv=use('readings/design_1024/challenge/individual',grid=1024,series=1)
j=sortedby(ss,'upper_retention')[0];l=sortedby(vv,'upper_retention')[0]
assert (j['map'],j['law'],j['group'])==('1','2','11')and (l['map'],l['law'],l['group'],l['slot'])==('1','2','8','23')
add('guaranteed and possible retention %','W year lower, W state and T record upper',[min(vec(y,'lower_retention'))*100,num(j['upper_retention'])*100,num(l['upper_retention'])*100],[99.9210,74.0794,61.1820],4,[1,-1,-1])
tag='SHELL'
pairs=use('local/stations/pairs');matched=filt(pairs,from_order=1,to_order=3)
count('matched locations','all pairs and construction 1 to 3',[len(pairs),len(matched)],[3189,875])
assert len(set(r['from_position']for r in matched))==len(set(r['to_position']for r in matched))==875
w=one(use('local/stations/T/path_change'),from_order=1,to_order=3,guard=1,side=1,law=1,variant=8)
assert int(w['n_shared'])==len(matched)
add('transfer factor','same paths only, dynamic air, open access',num(w['to_shared_peak'])/num(w['from_peak']),3.0253)
z=use('local/T/maxima',law=1,side=1,variant=8)
for guard,answer in [(1,122.34375),(2,119.53125)]:
 u=filt(z,guard=guard)
 assert len(u)==3 and set(vec(u,'angle_deg'))=={answer}
 add('peak angle '+str(guard),'all three constructions',min(vec(u,'angle_deg')),answer,5)
a=use('local/stations/T/beam_selection',variant=7,law=1)
assert set(vals(a,'beam_station'))=={385}
count('unreadable at beam angle','static air, all conditions and zero positions',[len(a),len(filt(a,raw_shell_position=0))],[18,15])
tag='ACCESS'
x=use('local/clearance/T/summary')
z=[r for r in x if r['mode']=='1'and num(r['minimum_ratio'])>.98 and r['cap_mm']in ('0','20')]
assert len(z)==2 and all(int(v['scenarios'])==90 and v['lower_size']==v['size'] for v in z)
count('minimum at 99 percent','T, cap 0 and 20 mm, mode 1',vals(sortedby(z,'cap_mm'),'size'),[3,31])
r=[r for r in use('local/clearance/R/summary',cap_mm=20,mode=1)if num(r['minimum_ratio'])>.98]
assert len(r)==1 and r[0]['size']=='31'
y=[r for r in use('local/clearance/R08/limiting',cap_mm=20,mode=1)if num(r['minimum_ratio'])>.98]
q=one(use('local/clearance/R/pitch/grid'),cap_mm=20,count=31)
assert len(y)==1
add('retention %','R07 fixed list tested in R08, R07 best regularly spaced 31',[num(y[0]['recovery'])*100,num(q['best'])*100],[88.5769,41.2490])
tag='CUTS'
id0=one(use('local/exchange/swaps'),member_a=33,member_b=36)['swap']
a=one(use('local/exchange/T/paired'),variant=8,sequence=3,law=1,wall=1,swap=id0)
add('common retention %','M33 and M36 swap, wall, air',num(a['common_recovery'])*100,92.1508)
v=[d for d in use('local/exchange/minimum',cohort=0,variant=0)if num(d['target'])>.98]
u=[d for d in use('local/exchange/optimal_masks',cohort=0,variant=0)if num(d['target'])>.98]
assert len(u)==len(v)==1 and v[0]['additional']=='3' and v[0]['optimal_masks']=='1'and u[0]['mask']=='22'
assert sorted(y for i,y in enumerate([23,33,36,3,6]) if int(u[0]['mask'])&(1<<i))==[6,33,36]
t=one(use('local/exchange/radius/best'),cohort=0,variant=0,level=1,count=3,mask=22)
add('critical radius %','joint mask 22, lower and upper',[num(t[k])*100 for k in ('lower','upper')],[5.2152,5.2152])
tag='MAGNITUDE'
y=use('reference_tests/estimates')
assert len(y)==69 and set(vals(y,'same'))==set(vals(y,'all_signs'))=={1}
for k,z in [(2,[32.3124,88.2240]),(3,[26.6566,82.6439])]:
 v=filt(y,group=k);assert len(v)==25
 add('bending peak error % '+str(k),'extrema over 25 models in this extrapolation group',rng([100*t for t in vec(v,'peak_bias')]),z)
tag='FIELD'
l=use('observation/summary');w=use('observation/influence/summary');r=use('observation/influence/weight',order=5)
assert len(r)==475 and set(vec(l,'angle_deg'))==set(vec(filt(w,rule=1),'angle'))=={90}
assert set(vec(filt(w,rule=2),'angle'))=={95.625}
add('peak of normalized histories, degrees','rule 2, powers 3 and 5',vec(filt(w,rule=2),'angle'),[95.625,95.625],3)
z=sortedby(r,'fixed_share')[-3:]
assert set(vals(z,'block'))=={324,325,326} and len(set(vals(z,'chunk')))==1
add('maximum loss and top block share %','order 5, eight angles and sum of shares for blocks 324 through 326',[num(one(l,order=5)['max'])*100,sum(vec(z,'fixed_share'))*100],[32.2846,80.5686])
assert len(table)==141 and len(H)==86
claims.extend(['ENVIRONMENT','CHORD','LOCAL','FIVE'])
tag='ENVIRONMENT'
env=use('factors/state_inputs')
weights=use('factors/weights')
assert len(env)==11 and len(weights)==2
count('case inputs','sum of all solver cases',sum(vals(env,'cases_verified')),56)
assert all(abs(round(num(r['p_bin_normalized']),4)-num(r['p_table']))<=2*math.ulp(num(r['p_table']))for r in env)
add('wind probability mass %','sum of unconditional bin masses',math.fsum(vec(env,'p_unconditional'))*100,92.8777)
add('air loss %','tabulated then normalized unrounded weights',vec(weights,'air_loss_pct'),[74.0623,74.0604])
tag='CHORD'
s=use('factors/section_screen')
z=use('factors/damage_screen')
assert len(s)==60 and len(z)==6
bad=[r for r in s if r['outside_if_host_is_chord']!='none_of_four']
count('outside selected ranges','all, wall ratio and chord ratio',[len(bad),len(filt(bad,outside_if_host_is_chord='tau')),len(filt(bad,outside_if_host_is_chord='gamma'))],[15,12,3])
assert not {'J6-M36','J22-M31','J14-M58'}.intersection(r['end']for r in bad)
add('ratios','minimum gamma and maximum tau',[min(vec(s,'gamma')),max(vec(s,'tau'))],[7.8571,1.3462])
assert max(vec(z,'arc_max_residual'))<0 and max(vec(z,'grid_max_residual'))<0
add('relative peak caps %','grid and arcs over both maps and three laws',[max(vec(z,'grid_share_upper_pct')),max(vec(z,'arc_share_upper_pct'))],[32.9625,33.1230])
tag='LOCAL'
g=use('factors/grid')
q=use('factors/continuous')
r=use('factors/tie')[0]
assert vec(g,'gain')==vec(q,'gain') and len(g)==70
assert all(num(u['dynamic_M31_upper'])<num(u['dynamic_M58_lower'])for u in q)
add('grid tie %','increase and losses at M36 and M31',[num(r[x])for x in ('increase_pct','loss_M36_pct','loss_M31_pct')],[.2655,74.0623,44.2985])
def at(lines,x):
    u,=[v for v in lines if abs(num(v['gain'])-x)<1e-12]
    return u
z=at(g,1.003)
a=at(q,1.003)
add('dynamic comparison','chosen, maximum and loss % at 0.3000%',[num(z[k])for k in ('dynamic_at_static','dynamic_peak','loss_pct')],[3.8794,6.9571,44.2377])
add('grid lead times 1000','M31 minus M36',1000*num(z['difference']),1.7548)
add('increase from grid to continuous','M36 lower times 1000 and M31 upper times 10000',[(num(a['M36_lower'])-num(z['static_M36']))*1e3,(num(a['M31_upper'])-num(z['static_M31']))*1e4],[2.3877,1.1199],4,[1,-1])
add('strict leads times 100000','M36 at 0.3100% then M31 at 0.3125%',[-num(at(q,1.0031)['gap_max'])*1e5,num(at(q,1.003125)['gap_min'])*1e5],[1.2732,4.0531],4,1)
assert num(a['gap_max'])<0<num(z['difference'])
tag='FIVE'
series=use('factors/retention')
m=use('factors/mixtures')
partition=use('factors/subdivision')
assert len(series)==192 and len(partition)==7
many=sum(sum(num(row[k])>1e-10 for k in ('M36','M31_1','M31_2','M31_3'))>1 for row in m)
assert sum(vals(series,'mixed'))==len(m)
count('static comparisons','all corners, LP rows and mixtures with several positive weights',[sum(vals(series,'corners')),len(m),many],[786432,64633,55642])
v=min(series,key=lambda row:num(row['joint_lower']))
assert num(v['start_gain'])==1 and v['law']=='2' and num(v['joint_lower'])==num(partition[-1]['lower'])
add('joint retained %','minimum across multiplier intervals and laws',100*num(v['joint_lower']),99.9248,4,1)
add('loss upper bound in basis points','16, 32 and 64 intervals',[10000*(1-num(t['lower']))for t in partition[-3:]],[11.2589,8.7616,7.5126],4,-1)
tag='PROBABILITY'
claims.append(tag)
a,b,c,d,e,f=[use('factors/state_'+s)for s in ('margins','loss','vertices','radius','damage','contrasts')]
assert len(a)==9 and len(b)==3 and len(d)==41 and len(e)==len(f)==11
assert min(vec(a,'least_margin'))>0 and max(vec(d,'radius'))==.00005
assert vec(e,'hub_ms')==vec(f,'hub_ms')==vec(env,'Uhub_ms')
assert all(abs(x-y)<=math.ulp(y) for x,y in zip(vec(f,'probability'),vec(env,'p_table'),strict=True))
n=sum(vals(a,'rows'))
count('contrast rows and probability vertices','sum of the nine row counts, number of vertices and all comparisons',[n,len(c),n*len(c)],[23930,2772,66333960])
for j,(k,scale,display)in enumerate([('grid_M31',1e5,8.9340),('arc_M36',1e4,1.2646)]):
    z=one(a,contrast=j+5)
    y=sorted(vec(f,k))
    value=math.fsum(x*r for x,r in zip(vec(f,k),vec(f,'probability'),strict=True))-.00005*(math.fsum(y[-5:])-math.fsum(y[:5]))
    assert abs(value-num(z['least_margin']))<1e-12 and abs(num(d[-1][k])-value)<1e-12
    add('minimum lead times '+str(int(scale)),k+' at probability radius 0.00005',value*scale,display,4,1)
for x in c:
    weights=[num(x['p'+str(j)])for j in range(1,12)]
    totals=[math.fsum(y*w for y,w in zip(vec(e,k),weights,strict=True))for k in ('original','after','peak')]
    assert abs(sum(weights)-1)<1e-12 and totals[2]>0
    ratios=[1-totals[0]/totals[2],1-totals[1]/totals[2],(totals[1]-totals[0])/totals[2]]
    assert max(abs(num(x[k])-v)for k,v in zip(('original','after','reduction'),ratios,strict=True))<1e-12
for j,k in enumerate(('original','after','reduction'),1):
    r=one(b,quantity=j)
    assert max(abs(num(r[t])-y)for t,y in zip(('lower','upper'),rng(vec(c,k)),strict=True))<1e-12
add('loss reduction, percentage points','paired extrema across all vertices',[x*100 for x in rng(vec(c,'reduction'))],[29.8195,29.8296],4,[1,-1])
assert set(active)==set(claims)
save(trace/'quantities.csv','family quantity selection computed displayed rule',table)
save(trace/'sources.csv','family file sha256',[[i,relation(n),H[n]]for i in claims for n in sorted(active[i])])
print(len(table),'values from',len(H),'files across',len(active),'families. Output folder',trace)
