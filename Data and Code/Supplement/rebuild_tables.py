from pathlib import Path
import csv,math,json,hashlib,sys,statistics
C=Path(__file__).resolve().parent
V=C/'results'
import re,tempfile,argparse
T=None
touched={};output={}
def digest(p):
    with p.open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def load(s):
    f=V/(s+'.csv') if not s.startswith('inputs/') else C/(s+'.csv')
    touched[s]=digest(f)
    with f.open(encoding='utf-8-sig',newline='') as h:return list(csv.DictReader(h))
def get(rows,**filters):
    return [r for r in rows if all(float(r[k])==v if isinstance(v,(int,float))else r[k]==v for k,v in filters.items())]
def one(rows,**filters):
    r=get(rows,**filters)
    assert len(r)==1,(filters,len(r))
    return r[0]
def same(a,b,rtol=2.e-11):
    assert math.isclose(float(a),float(b),rel_tol=rtol,abs_tol=1e-13),(a,b)
def emit(key,fields,rows):
    columns=fields.split()
    assert rows and all(len(r)==len(columns)for r in rows)
    f=T/('Table_'+key+'.csv');T.mkdir(exist_ok=True)
    with f.open('w',encoding='utf-8-sig',newline='')as h:
        w=csv.writer(h,lineterminator='\n');w.writerow(columns);w.writerows(rows)
    output[key]={'sha256':digest(f),'rows':len(rows),'inputs':touched.copy()}
    touched.clear()
def exposures():
    env=load('inputs/environment');jobs=load('inputs/jobs')
    assert len(env)==11 and len(jobs)==56
    same(math.fsum(float(v['probability'])for v in env),1)
    block=[];paired=[]
    for g,e in enumerate(env,1):
        a=get(jobs,group=g,series='aligned');b=get(jobs,group=g,series='oblique')
        assert len(a)==3 and len(b)==1 and b[0]['record']==one(a,realization=7)['record']
        d=math.fsum(float(r['annual_blocks'])for r in a)
        same(d,52560*float(e['probability']))
        paired.append([len(a),len(b),len(get(jobs,group=g))-len(a)-len(b)])
        block.append(d)
    assert all(float(r['annual_blocks'])==0 for r in jobs if r['series']!='aligned')
    values=[]
    for p in 'DI':
        d='studies/T_'+p+'/'
        peak=one(load(d+'fixed_vs_moving'),law=3)
        groups=load(d+'records')
        weights={int(r['slot']):float(r['weight'])for r in groups}
        a=[[]for i in env]
        direct=load(d+'record_values')
        assert len(direct)==len(groups)*3840
        for r in get(direct,position=int(peak['position'])):
            k=int(r['slot']);g=int(one(groups,slot=k)['group'])
            a[g-1].append(weights[k]*float(r['air']))
        assert all(len(f)==3 for f in a)
        same(math.fsum(map(math.fsum,a)),peak['fixed'])
        values.append([100*math.fsum(f)/float(peak['fixed'])for f in a])
        del direct
    o=[]
    for g,e in enumerate(env):
        o.append([g+1,*[e[k]for k in ('Uhub_ms','Hs_m','Tp_s','Uw_ms','probability')],block[g],*paired[g],values[0][g],values[1][g]])
    emit('S1','group wind_m_s significant_height_m peak_period_s wind_Uw_m_s probability blocks aligned paired diagnostic D_air_share_pct I_air_share_pct',o)
laws=['Air','CP','Free']
def cost():
    a=[]
    for tag in ['T_D','T_I','R_D','R_I','W_D','W_I','X']:
        d='studies/'+tag+'/';u=load(d+'audit');v=load(d+'screen_cost')
        z=one(v,method=3)
        assert len(u)==len(v)==3 and all(int(r['wrong'])==0 for r in u)
        b=[tag,z['positions'],z['records'],z['full'],*[x['queries']for x in v],100*float(z['fraction']),sum(int(x['wrong'])for x in u),max(abs(float(x['annual_error']))for x in u)]
        for root in ['timing/','timing_repeat/timing/']:
            m=load(root+tag+'/summary')
            assert all(int(r['queries'])==int(one(m,method=int(r['method'])+1)['queries']) for r in v)
            t=[float(one(m,method=i)['median_s'])for i in range(1,5)]
            b.extend([*t,t[0]/t[3],min(range(1,5),key=lambda j:t[j-1])])
        a.append(b)
    emit('S4','study locations records full single mixture spectrum spectrum_pct wrong max_relative_error full_s_1 single_s_1 mixture_s_1 spectrum_s_1 speedup_1 fastest_1 full_s_2 single_s_2 mixture_s_2 spectrum_s_2 speedup_2 fastest_2',a)
def positions():
    a=[]
    for p in 'DI':
        d='studies/T_'+p+'/'
        q=load(d+'locations');r=load(d+'budget/choices');m=load(d+'budget/summary')
        resp=load(d+'fixed')
        for level in (1,2,3):
            z=one(m,scenario=level)
            pos=sorted(int(f['position'])for f in get(r,scenario=level))
            assert len(pos)==int(z['upper_size'])==int(z['lower_size'])
            assert float(z['lower_fraction'])>=float(z['threshold'])-1e-9
            section=get(resp,position=pos[0])
            assert section
            loss=[]
            for law in ['air','cp','free']:
                u=[float(w[law])for w in resp]
                loss.append(100*(1-max(u[v-1]for v in pos)/max(u)))
            for j in pos:
                t=one(q,position=j)
                a.append([p,z['threshold'],len(pos),z['lower_fraction'],*loss,j,t['section'],'J'+t['joint']+'–M'+t['member'],t['theta_deg']])
    emit('S5','map target count floor air_loss_pct cp_loss_pct free_loss_pct position section end angle_deg',a)
def m26():
    a=[]
    s=load('angles/T/M26')
    u=load('synchronous/T/annual')
    r=load('synchronous/T/record_damage')
    for i,label in enumerate('ID',1):
        for j,law in enumerate(laws,1):
            b=one(s,path=i,law=j);assert int(b['point'])==4
            v=one(u,path=i,law=j,point=4)
            same(v['weighted_cycles'],b['P4'])
            rr=get(r,path=i,point=4)
            assert len(rr)==33
            same(math.fsum(float(t['weighted_'+law.lower()])for t in rr),b['P4'])
            same(1-float(b['P4'])/float(b['upper']),b['loss_high'])
            a.append([label,law,b['P3'],b['P4'],b['n_matched'],b['moving'],b['best_deg'],b['lower'],b['upper'],100*float(b['loss_low']),100*float(b['loss_high']),b['grid']])
    emit('S2','map law P3 P4 at_P4 moving highest_sample_deg lower upper loss_lower_pct loss_upper_pct grid',a)
def resolution():
    a=[]
    pairs=load('resolution/definitions')
    for m in 'DI':
        g=load('resolution/'+m+'_global');e=load('resolution/'+m+'_sections')
        for i,setting in enumerate(pairs,1):
            assert int(setting['contrast'])==i
            r=get(g,contrast=i,scope=1);y=get(g,contrast=i,scope=2)
            q=get(e,contrast=i,scope=1);h=get(e,contrast=i,scope=2)
            assert len(r)==len(y)==9 and len(q)==len(h)==540
            def shift(k):
                return 100*max(abs(float(s['ratio'])-1)for s in k)
            for b in r+y:
                same(float(b['ratio']),float(b['alternative_peak'])/float(b['base_peak']))
                assert int(b['flagged'])==int(abs(float(b['ratio'])-1)>.05 or int(b['same_end'])==0)
            a.append([m,i,setting['variant'],setting['baseline'],sum(int(b['flagged'])for b in r),sum(1-int(b['same_end'])for b in r),sum(1-int(b['same_position'])for b in y),shift(r),shift(y),shift(q),shift(h)])
    emit('S3','map contrast variant base flags end_changes annual_changes record_max_pct annual_max_pct end_record_max_pct end_annual_max_pct',a)
def information():
    a=[]
    b='local/exchange/'
    z=load(b+'minimum');m=load(b+'optimal_masks');q=load(b+'radius/best')
    def name(mask):
        return '+'.join('M'+str(k)for i,k in enumerate((23,33,36,3,6))if mask&(1<<i))
    for j,r in enumerate(z):
        spec={k:float(r[k])for k in ('cohort','variant','target')}
        g=get(m,**spec)
        assert len(g)==int(r['optimal_masks'])
        n=int(r['additional'])
        u=one(q,**spec,count=n);v=one(q,**spec,count=5)
        for row in g:
            assert int(row['mask']).bit_count()==n and float(row['recovery'])>=spec['target']-1.e-10
        a.append([int(spec['cohort']),int(spec['variant']),spec['target'],n,len(g),r['recovery_no_extra'],r['best_at_minimum'],' or '.join(name(int(w['mask']))for w in g),name(int(u['mask'])),u['lower'],u['upper'],v['lower'],v['upper']])
    emit('S11','cohort variant target extra_count optimal_count common_no_extra best_exact all_exact_choices best_radius_choice low high all_low all_high',a)
def bands():
    a=[]
    for start,stop in ('ID','DI'):
        d='pairs/T_'+stop+'_from_T_'+start+'/conditional/'
        m=load(d+'bands');u=load(d+'cells')
        v=load(d+'boundary')if (V/(d+'boundary.csv')).exists()else []
        for i,law in enumerate(laws,1):
            b=get(m,law=i);w=get(v,law=i);h=get(u,law=i,state=1)
            end=-1
            for j,r in enumerate(b,1):
                assert end<float(r['lower'])<=float(r['upper']) and int(r['band'])==j
                end=float(r['upper'])
                f=[e for e in h if float(e['min_loss'])>=float(r['lower'])-1e-7 and float(e['max_loss'])<=end+1e-7]
                assert len(f)==int(r['cells'])
                sections=sorted(set(int(w0['section'])for w0 in f))
                tied=['']*3 if not w else [w[0]['tv'],min(float(u1['loss'])for u1 in w),max(float(u1['loss'])for u1 in w)]
                a.append([start,stop,law,j,len(f),' '.join(map(str,sections)),r['lower'],r['upper'],*tied])
    emit('S8','choice evaluation law band feasible_pairs choice_ends lower upper boundary_tv boundary_low boundary_high',a)
def repair():
    a=[]
    d='local/clearance/joint/'
    s=load(d+'summary');w=load(d+'critical');x=load(d+'stations')
    for row in s:
        level=float(row['threshold'])
        added=sorted(int(u['station'])for u in get(x,threshold=level,plan=2,in_original=0))
        assert len(added)==int(row['add_count'])==int(row['add_lower'])
        assert int(row['open_lower'])==int(row['open_count'])
        for j,name in enumerate(('R07','R08','R09','R08+09','W','T'),1):
            group=get(w,threshold=level,cohort=j)
            vals=[float(one(group,plan=i)['recovery'])for i in [1,2,3]]
            assert min(vals[1:])>=level-1e-9
            a.append([level,name,int(row['frozen']),len(added),int(row['open_count']),*vals,' '.join(map(str,added))])
    emit('S10','target set frozen_count additions redesign_count frozen_recovery augmented_recovery redesign_recovery added_stations',a)
def contrast():
    out=[]
    for series in ('T','R','W'):
        s='mechanism/'+series+'/'
        r=load(s+'spectrum/contrast')
        d=load(s+'matched/decisions')
        for law,name in enumerate(['Air','CP','Free'],1):
            a=one(r,source=3,branch=3,law=law)
            v=one(d,branch=3,law=law)
            assert a['rival']==v['matched'] and a['reference']==v['reference']=='2914'
            assert int(a['rival'])in (3318,3319)
            same(float(a['ratio_D'])+float(v['loss_matched']),1)
            same(math.log(float(a['ratio_comparison'])/float(a['ratio_D'])),sum(float(a[t])for t in ('rms','variation','shape','knee')))
            if law==3:assert abs(float(a['knee']))<1.e-12
            assert abs(float(a['rms']))<1.e-12
            out.append([series,name,a['reference'],a['rival'],((int(a['rival'])-1)%64)*360/64,*[a[k]for k in ('ratio_D','ratio_comparison','rms','variation','shape','knee','log_change','residual')],100*float(v['loss_matched'])])
    emit('S6','sample law reference rival angle_deg original matched rms variation shape knee change residual loss_pct',out)

def thresholds():
    r=load('mechanism/T/direction/switch')
    a=load('studies/T_D/locations')
    out=[]
    for row in r:
        ids=[int(row[k])for k in ('point','first','winner')]
        names=[]
        for i in ids:
            if i:
                z=a[i-1];assert int(z['position'])==i
                names.append('M'+z['member'])
            else:names.append('')
        if ids[2]:
            assert names[0]!=names[2] and float(row['lower'])<=float(row['upper']) and int(row['possible'])>=1
        if ids[1]:assert float(row['rho_point'])<=1
        out.append([['D','I','Fit','Rev','Adj'][int(row['branch'])],['Air','CP','Free'][int(row['law'])-1],*ids,*names,*[row[k] if row[k]!='NaN' else '' for k in ('rho_point','lower','upper','possible','margin','exclusion')]])
    emit('S7','field law initial next_point new_end_point member next_member new_member point_radius end_lower end_upper possible margin exclusion',out)

def empirical():
    rare=load('mechanism/T/direction/rare')
    out=[]
    for l,law in enumerate(('Air','CP','Free'),1):
        d=load('resampling/law_'+str(l)+'/intervals')
        for grid in (8,64,0):
            rows=get(d,grid=grid)


            n=27**11
            for r in rows:
                assert int(r['total'])==n==sum(int(r[k])for k in ('M36','M31','unclassified'))
            lo=max(int(t['M36'])for t in rows)
            hi=n-max(int(t['M31'])for t in rows)
            assert 0<=lo<=hi<=n
            out.append(['I',law,grid if grid else 'circle','M36',n,lo,n-hi,hi-lo,lo/n,hi/n,(hi-lo)/n,'',''])
        r=one(rare,law=l)
        lo,other,unk=[int(r[j])for j in ('switches','retained','uncertain')]
        assert int(r['total'])==n==lo+other+unk
        same(lo/n,r['lower']);same(1-other/n,r['upper'])
        assert int(r['alternate'])==2913
        out.append(['D',law,64,'2913',n,lo,other,unk,lo/n,(n-other)/n,unk/n,r['none_lower'],r['none_upper']])
    emit('S9','map law grid event total strict opposite unresolved lower upper width none_lower none_upper',out)


from decimal import Decimal as Dec, ROUND_FLOOR,ROUND_CEILING,ROUND_HALF_EVEN
def show(n,y=4,direct=0):
 if n is None or n=='':return 'None'
 v=Dec(str(n)).quantize(Dec(10)**(-y),rounding=[ROUND_HALF_EVEN,ROUND_CEILING,ROUND_FLOOR][direct])
 assert v!=0 or float(n)==0,(n,v)
 return f'{v:.{y}f}'.replace('-','−')
def op(n):return f'{float(n):g}'
def angle(n):return format(Dec(n).normalize(),'f')
def txt(n):return f'{int(n):,}'
def pct(n,prec=4,direct=0):return show(Dec(n)*100,prec,direct)
def local_gap():
    grid=load('factors/grid')
    arc=load('factors/continuous')
    tie=load('factors/tie')
    assert len(tie)==1 and len(grid)==len(arc)==70
    assert 1.00265<float(tie[0]['gain'])<1.00266
    data=[]
    for gain in (1.,1.00265,1.00266,1.003,1.0031,1.003125,1.004):
        i=one(grid,gain=gain)
        j=one(arc,gain=gain)
        same(float(i['static_M31'])-float(i['static_M36']),i['difference'])
        same(float(j['M31_lower'])-float(j['M36_upper']),j['gap_min'])
        same(float(j['M31_upper'])-float(j['M36_lower']),j['gap_max'])
        same(100*(1-float(i['dynamic_at_static'])/float(i['dynamic_peak'])),i['loss_pct'])
        assert int(i['dynamic_point'])==2914
        winner={1152:'M36',3321:'M31'}[int(i['static_point'])]
        assert (winner=='M36')==(gain<1.00266)
        assert float(j['gap_max'])<0 if gain<=1.0031 else float(j['gap_min'])>0
        data.append([i['increase_pct'],i['difference'],j['gap_min'],j['gap_max'],winner,i['dynamic_at_static'],i['loss_pct']])
    emit('S12','increase_pct grid_gap continuous_lower continuous_upper grid_choice dynamic_at_choice grid_loss_pct',data)

def fin(i):return T/f'Table_S{i}.csv'
def gettabs():
 d={}
 def add(n,h,w,f,note,items=None):
    if items is None:items=rows(fin(n))
    tab={'header':h.split('|'),'weights':w,'note':note}
    tab['body']=[f(v)for v in items];assert all(len(z)==len(tab['header'])==len(w)for z in tab['body'])
    assert all(isinstance(l,str) for r in tab['body']for l in r)
    d['T'+str(n)]=tab
 add(1,'State|Wind\n(m/s)|Height\n(m)|Period\n(s)|Probability|Annual\nblocks|D share\n(%)|I share\n(%)',[8,10,11,11,15,16,13,13],lambda a:[a['group'],op(a['wind_m_s']),show(a['significant_height_m'],2),show(a['peak_period_s'],2),show(a['probability']),show(a['blocks'],3),show(a['D_air_share_pct']),show(a['I_air_share_pct'])],
 'Wind is the mean at hub height. Height and period denote significant wave height and spectral peak period. Probabilities divide 52,560 ten-minute blocks among 11 states. Three aligned records share each state total equally. The last columns give contributions to annual air damage at J14–M58, 185.625°, under dynamic recovery (D) and J6–M36, 354.375°, under static transfer (I). Each column uses its own annual total.')
 add(2,'Map|Law|P3|P4|P4\ncount|Sample\nangle (°)|Peak interval|Loss\n(%)',[8,8,11,11,9,14,27,11],lambda a:[a['map'],a['law'],show(a['P3']),show(a['P4']),a['at_P4'],show(a['highest_sample_deg']),show(a['lower'],5,-1)+' to '+show(a['upper'],5,1),show(a['loss_upper_pct'],4,1)],
 'P3 and P4 give annual damage at 90° and 135°. The count gives the number of the 33 aligned records in which P4 attains the eight-angle peak. Sample angle gives a maximizer on 512 angles. The interval encloses the continuous peak and loss bounds the eight-angle annual deficit from above. D and I denote dynamic and static transfer. CP and Free denote cathodic protection and free corrosion.')
 add(3,'Map|Change|Flags|End\nshifts|Single\n(%)|Annual\n(%)|End per\nrecord (%)|End per\nyear (%)',[8,17,9,9,12,12,16,15],lambda a:[a['map'],['6 modes','3 elements','Half step','30 modes','Combined'][int(a['contrast'])-1],a['flags'],a['end_changes']]+[show(a[k])for k in ['record_max_pct','annual_max_pct','end_record_max_pct','end_annual_max_pct']],
 'Each row compares R07 at 10, 12 and 24 m/s under three curves. A flag indicates a peak change above 5% in magnitude or a change of leading end. The first three comparisons and Combined use 21 modes, two elements per member and 0.005 s as the reference. The 30-mode comparison holds the step at 0.0025 s. Combined changes both the mode count and time step. Single and Annual give maximum absolute relative changes in the jacket peak per record and after one substitution in the year. The last columns take maxima over the 60 ends. D and I denote dynamic and static transfer.')
 add(4,'Set|Full|Single|Mixture|Spectrum|Count\n(%)|Ratio 1|Ratio 2',[8,13,13,13,15,13,13,13],lambda a:[a['study'].replace('_',' ')]+[txt(a[k])for k in ['full','single','mixture','spectrum']]+[show(a[k])for k in ['spectrum_pct','speedup_1','speedup_2']],
 'One count uses one record and one location. Single uses one comparator. Mixture combines comparators. Spectrum adds the ranked range bound. Count divides spectrum by full counts. Each ratio divides the median full time by the median spectrum time over four single-threaded rounds in one of two timing series. T uses 33 aligned records. R and W use 11 paired records at 0° and +45°. D and I denote dynamic and static transfer. X uses six prescribed histories on a four-leg frame.')
 five=[r for r in rows(fin(5))if Dec(r['target'])>Dec('.98')]
 order=sorted(set(a['end']for a in five),key=lambda a:tuple(map(int,re.findall(r'\d+',a))))
 def f5(end):
    return [end]+[', '.join(angle(x['angle_deg'])for x in five if x['map']==m and x['end']==end)or 'None'for m in 'DI']
 assert [sum(z['map']==m for z in five)for m in 'DI']==[9,15]
 add(5,'Brace end|D angles (°)|I angles (°)',[20,31,49],f5,
 'Each entry gives a fixed local angle on a 64-angle grid. None indicates an unused end in that list. Dynamic (D) and static (I) lists contain nine and fifteen readings. The 33 aligned histories admit arbitrary nonnegative weights of positive total. Each history has one range law shared by all positions. The concave factor multiplying the cubic cost may differ between histories.',order)
 def f6(a):
    if a['law']=='Free':assert abs(float(a['knee']))<1e-13
    return [a['sample'],a['law'],angle(a['angle_deg'])]+[show(a[k])for k in ['original','matched','variation','shape']]+['0'if a['law']=='Free' else show(a['knee']),show(a['loss_pct'])]
 add(6,'Set|Law|Angle\n(°)|Initial\nratio|Final\nratio|Variation|Shape|Knee|Loss\n(%)',[7,8,12,11,11,14,11,12,12],f6,
 'The ratio compares the listed J22–M31 angle to J14–M58 at 185.625°. The final field reflects the residual and matches the local dynamic root mean square in each record. Variation, shape and knee are additive changes in the natural logarithm of the ratio. The single-slope law has zero knee term by identity. Loss is the dynamic deficit at the reflected winner. T contains all aligned records. R and W use paired R07 seeds at 0° and +45°. CP and Free denote cathodic protection and free corrosion.')
 loc={x['position']:x for x in rows(V/'studies/T_D/locations.csv')}
 def pos(n):
    if n=='0':return 'None'
    a=loc[n];return 'M'+a['member']+' · '+angle(a['theta_deg'])+'°'
 def f7(a):
    mid=(Dec(a['end_lower'])+Dec(a['end_upper']))/2 if a['end_upper'] else None
    return [a['field'],a['law'],pos(a['initial']),pos(a['next_point']),show(a['point_radius'],6),pos(a['new_end_point']),show(mid,6)]
 add(7,'Field|Law|Initial point|First rival|Point\nfraction|Other end|End\nfraction',[8,8,19,19,13,19,13],f7,
 'Fractions measure redistribution from equal shares at fixed annual state totals. None means that the event is excluded throughout the domain. The end fraction is the midpoint of the computed interval. M31, M36 and M58 refer to J22, J6 and J14, respectively. D is the dynamic field. The other fields match its local root mean square per record. I uses static transfer, Fit the static projection, Rev the reflected residual and Adj the change from I to the projection. CP and Free denote cathodic protection and free corrosion.')
 add(8,'Pick|Score|Law|Band|Selected\nmember|Pairs|Lower loss\n(%)|Upper loss\n(%)',[9,10,11,10,16,10,17,17],lambda a:[a['choice'],a['evaluation'],a['law'],a['band'],{'18':'M36','52':'M31','46':'M58'}[a['choice_ends']],a['feasible_pairs'],pct(a['lower'],4,-1),pct(a['upper'],4,1)],
 'Pick selects the location. Score evaluates it against its own peak. Both 64-angle grids use identical shares within the 11 fixed state totals. The pair count includes all feasible combinations of winners at ties. Each band merges overlapping intervals, with endpoints rounded outwards. D and I denote dynamic and static transfer. CP and Free denote cathodic protection and free corrosion.')
 def f9(a):
    n=Dec(a['total']);assert n==27**11
    b=Dec(a['strict']);u=Dec(a['unresolved'])
    assert b+u+Dec(a['opposite'])==n
    return [a['map'],a['law'],a['grid'].capitalize(),a['event'].replace('2913','180°'),show(10**6*b/n,4,-1),show(10**6*(b+u)/n,4,1),show(10**6*u/n,4,1)]
 add(9,'Map|Law|Angles|Event|Lower|Upper|Unresolved',[9,10,12,10,20,20,18],f9,
 'Each draw resamples three times within each of 11 states. For static transfer I, the event is a strict lead of M36 over M31. Circle allows continuous angles. For dynamic recovery D, the event is a strict lead of 180° over 185.625° on M58. The lower and upper values count verified wins without and with the unresolved draws. All three probability columns use one million as the scale and round outwards independently. CP and Free denote cathodic protection and free corrosion.')
 add(10,'Target|Set|Kept|Added|New\nsize|Original\n(%)|Extended\n(%)|Reselected\n(%)',[11,13,9,11,10,15,16,17],lambda a:[pct(a['target'],0)+'%',a['set'],a['frozen_count'],a['additions'],a['redesign_count']]+[pct(a[k])for k in ['frozen_recovery','augmented_recovery','redesign_recovery']],
 'Kept is the number of stations chosen in R07. Added gives the minimum increment and New size the minimum with free reselection. The last three columns give the least recovery within each set over the open case and thresholds through 20 mm. R08+09 pools the other aligned realizations, T includes all three and W rotates R07 waves by +45°. Extension and reselection use all six sets.')
 def f11(a):
    label={('1','8'):'T D',('1','9'):'T U',('1','10'):'T E',('1','0'):'T joint',('2','8'):'R D',('3','8'):'W D',('0','0'):'All'}[a['cohort'],a['variant']]
    return [label,pct(a['target'],0)+'%',a['extra_count'],a['optimal_count'],pct(a['best_exact']),pct(a['low'],5,-1),pct(a['all_low'],5,-1)]
 add(11,'Set|Target|Extra\ncuts|Tied\nsets|Recovery\n(%)|Minimum set\nradius (%)|Five cuts\nradius (%)',[12,11,10,10,16,22,18],f11,
 'T uses 33 aligned histories. R and W use 11 paired seeds. D and U close equilibrium at M6 and M3. E shares the imbalance equally. T joint spans all three closures. All covers 90 conditions. The tied sets are the minimum designs under exact observation. Recovery gives the best guarantee at that size. The last columns round down the largest first conflict radius at the minimum size and the radius with all five cuts. Error is relative to the centred six-cut norm per record and quantity. The guarantee holds strictly below the conflict radius.')
 def f12(a):
    return [show(a['increase_pct']),show(Dec(a['grid_gap'])*1000),show(Dec(a['continuous_lower'])*1000,4,-1),show(Dec(a['continuous_upper'])*1000,4,1),a['grid_choice'],show(a['dynamic_at_choice']),show(a['grid_loss_pct'])]
 add(12,'Increase\n(%)|Grid gap|Lower\nbound|Upper\nbound|Grid\nchoice|Dynamic\ndamage|Loss\n(%)',[13,15,15,15,12,15,14],f12,
 'All three stress concentration factors on J22–M31 increase together in both maps. The 33 aligned records have equal shares within each state. Gaps are static air peaks on M31 minus those on M36, multiplied by 1,000. Bounds on the continuous gap round outwards. The last three columns give the static choice on the 64-angle grid, its dynamic annual damage and the loss relative to the dynamic grid peak of 6.9571 on M58.')
 return d

def rows(path):
    with path.open('r',encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def main():
    global T
    if not __debug__:
        raise RuntimeError("Enable assertions")
    args=argparse.ArgumentParser(description='Rebuild unrounded and formatted tables from the stored scientific outputs.')
    args.add_argument('--out',type=Path)
    dest=args.parse_args().out
    if dest is None:
        T=Path(tempfile.mkdtemp(prefix='tables_'))
    else:
        T=dest.resolve()
        T.mkdir(exist_ok=True,parents=True)
        if any(T.iterdir()):
            raise ValueError('Please select an empty output folder.')
    for calc in (exposures,m26,resolution,cost,positions,contrast,thresholds,bands,empirical,repair,information,local_gap):
        calc()
    tabs=json.loads(json.dumps(gettabs()))
    assert len(tabs)==len(output)==12
    bm=json.loads((C/'display'/'table_cells.json').read_text(encoding='utf-8'))
    for i in range(1,13):
        name='S'+str(i)
        f=T/('Table_'+name+'.csv')
        rec=output[name]
        assert digest(f)==digest(C/'display'/f.name),name
        tab=tabs['T'+str(i)]
        assert bm['T'+str(i)]==tab,name
        with (T/('Printed_'+name+'.csv')).open('w',encoding='utf-8-sig',newline='') as stream:
            writer=csv.writer(stream,lineterminator='\n')
            writer.writerow(tab['header'])
            writer.writerows(tab['body'])
        rec['display_rows']=len(tab['body'])
        rec['display_cells']=sum(len(z) for z in tab['body'])
        print(name,rec['rows'],'input rows',rec['display_rows'],'display rows')
    (T/'sources.json').write_text(json.dumps({'tables':output,'program':digest(Path(__file__))},ensure_ascii=False,indent=2)+'\n',encoding='utf8')
    print('The unrounded tables and all displayed cells agree. Output folder',T)
if __name__=='__main__':main()
