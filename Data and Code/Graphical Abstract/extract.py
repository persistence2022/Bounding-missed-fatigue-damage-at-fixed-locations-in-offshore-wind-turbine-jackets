from math import sqrt, cos, sin, radians, hypot, isclose, fsum
import csv, sys, re, math, hashlib, json, zipfile, importlib.util
from pathlib import Path
from lxml import etree as et

def table(p):
    with p.open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))

def digest(p):
    with p.open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()

def verified(value,check):
    if not isclose(float(value),float(check),abs_tol=1e-12,rel_tol=1e-12):
        raise ValueError((value,check))

def paper(p):
    with zipfile.ZipFile(p) as z:
        d=et.fromstring(z.read('word/document.xml'))
    return ' '.join(''.join(p.xpath('.//w:t/text()|.//m:t/text()',namespaces=d.nsmap))for p in d.xpath('//w:p',namespaces=d.nsmap))

def projection(x,y,z):
    a,b=radians(-82),radians(11)
    return [-sin(a)*x+cos(a)*y,cos(a)*sin(b)*x+sin(a)*sin(b)*y-cos(b)*z,cos(b)*cos(a)*x+cos(b)*sin(a)*y+sin(b)*z]

def retrieve_segments(p,jacket):
    with zipfile.ZipFile(p) as z:
        root=et.fromstring(z.read('ppt/slides/slide1.xml'))
    ns=root.nsmap
    group,=root.xpath('.//p:grpSp[p:nvGrpSpPr/p:cNvPr[@name="Three members in the 15 MW frame"]]',namespaces=ns)
    frame=group.find('p:grpSpPr/a:xfrm',ns)
    for key in ['Off','Ext']:
        assert dict(frame.find('a:ch'+key,ns).attrib)==dict(frame.find('a:'+key.lower(),ns).attrib)
    joints={str(j):projection(*pos)for j,pos in jacket['nodes_m'].items()}
    segments=[];maxdev=0.;all_members=set()
    for el in group.findall('p:cxnSp',ns):
        tag=el.find('p:nvCxnSpPr/p:cNvPr',ns).get('name')
        m=re.fullmatch(r'M(\d+) J(\d+) to J(\d+) \d+',tag)
        if not m:continue
        member,i,j=m.groups();a,b,dia=jacket['connectivity_and_diameter_m'][member]
        assert (a,b)==(int(i),int(j))
        t=el.find('p:spPr/a:xfrm',ns)
        x,y=[int(t.find('a:off',ns).get(k))/12700 for k in ('x','y')]
        w,h=[int(t.find('a:ext',ns).get(k))/12700 for k in ('cx','cy')]
        assert not t.get('rot')
        if t.get('flipH')in ('1','true'):x+=w;w=-w
        if t.get('flipV')in ('1','true'):y+=h;h=-h
        ends=[[(x-92)/2.75,(y-104)/2.75],[(x+w-92)/2.75,(y+h-104)/2.75]]
        p1,p2=joints[i],joints[j]
        dx,dy=p2[0]-p1[0],p2[1]-p1[1]
        params=[]
        for u,v in ends:
            f=((u-p1[0])*dx+(v-p1[1])*dy)/(dx**2+dy**2)
            dist=hypot(u-p1[0]-f*dx,v-p1[1]-f*dy)
            maxdev=max(maxdev,dist)
            assert -.001<f<1.001 and dist<.001,(tag,f,dist)
            params.append(f)
        assert params[1]>params[0]
        thickness=int(el.find('p:spPr/a:ln',ns).get('w'))/12700/2.75
        assert abs(thickness-dia)<.0001
        segments.append([int(member),*ends,dia,(p1[2]+p2[2])*.5])
        all_members.add(int(member))
    assert all_members==set(range(1,64))
    return dict(joints=joints,interface=projection(*jacket['interface_m']),segments=segments,max_axis_error_m=maxdev)

def collect(u):
    data=u/'Data and Code'
    ledger=[]
    def get(rel):
        f=u/rel
        ledger.append(dict(resource=rel,bytes=f.stat().st_size,sha256=digest(f)))
        return f
    def datafile(rel):return get('Data and Code/'+rel)
    geom=None
    if (u/'Marine_Structures/Main_Manuscript.docx').is_file():
        for fname,match in [('Main_Manuscript',['74.0623','354.375','185.625','6.9571','1.8045','356.555','356.625','356.6','99.9%']),('Supplementary_Information',['356.555','356.625','356.6','0.625','9.9492','9.9494'])]:
            words=paper(get('Marine_Structures/'+fname+'.docx'))
            for t in match:assert t in words,(fname,t)
        for name in ('1','2','4','8','S30','S33'):
            section='Supplementary_Information' if name.startswith('S') else 'Main_Manuscript'
            get(f'Figures/{section}/Figure_{name}/Figure_{name}.pdf')
        get('Figures/Main_Manuscript/Figure_2/Figure_2.pptx')
        geom=get('Figures/Supplementary_Information/Figure_S30/Figure_S30.pptx')
        for name in ['Graphical_Abstract.pptx','Graphical_Abstract.pdf']:get(name)
    for item in ('structure/nodes','structure/members','structure/properties'):
        q=datafile('Main Figures/Geometry/inputs/'+item+'.csv')
        s=datafile('Supplement/inputs/'+item+'.csv')
        assert table(q)==table(s)
    for name in ['Analysis/parameters.json','Analysis/inputs/environment.csv','Derived/angular_limits.csv','Sources.md']:
        datafile(name)
    for name in ('T_D','T_I'):
        for key in ['record_values','records','locations','fixed']:
            datafile('Supplement/results/studies/'+name+'/'+key+'.csv')
    for name in ('endcaps','sites','necessary','retained'):datafile('Supplement/results/readings/integer/'+name+'.csv')
    prep=datafile('Graphical Abstract/prepare.py')
    spec=importlib.util.spec_from_file_location('paper_calculations',str(prep))
    calc=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(calc)
    payload=calc.collect(data)
    base=json.loads(datafile('Graphical Abstract/inputs.json').read_text(encoding='utf-8-sig'))
    assert json.loads(json.dumps(payload))==base
    source=datafile('Main Figures/Workflow/figures/geometry/turbine.json')
    saved=json.loads(source.read_text(encoding='utf-8-sig'))['projection']
    native=saved if geom is None else retrieve_segments(geom,base['jacket'])
    assert json.loads(json.dumps(native))==saved
    base['projection']=native
    ddir='Main Figures/Results/display/'
    law=table(datafile(ddir+'Figure_4/e.csv'))[0]
    assert [int(law[k])for k in ('reference','law','best','transferred')]==[1,1,2914,1152]
    assert float(law['angle_loss_pct'])==0
    nominal=base['annual_air']
    verified(nominal['missed_percent'],law['end_loss_pct'])
    profiles={}
    loc=table(data/'Supplement/results/studies/T_D/locations.csv')
    fixed={model:table(data/('Supplement/results/studies/T_'+model+'/fixed.csv'))for model in ['D','I']}
    for panel,m,j in [('b','58',14),('c','36',6)]:
        prof=table(datafile(ddir+'Figure_4/'+panel+'.csv'))
        assert len(prof)==65
        assert prof[0]['position']==prof[-1]['position']
        for i,row in enumerate(prof):
            pos=int(row['position'])
            a=loc[pos-1]
            assert int(a['position'])==pos and a['member']==m and int(a['joint'])==j
            assert float(a['theta_deg'])==i%64*360/64 and float(row['degrees'])==i*360/64
            for model in ('D','I'):
                verified(row[model],fixed[model][pos-1]['air'])
        profiles[m]=[[int(r['position']),float(r['degrees']),float(r['D']),float(r['I'])] for r in prof[:-1]]
    a=max(profiles['36'],key=lambda x:x[2]);b=max(profiles['58'],key=lambda x:x[2])
    assert a[0]==1152 and b[0]==2914 and max(profiles['36'],key=lambda x:x[-1])==a
    assert all(i[2]>j[2]for i,j in zip(profiles['58'],profiles['36']))
    verified(a[2],nominal['dynamic_at_static']);verified(b[2],nominal['dynamic_peak'])
    verified(100*(1-a[2]/b[2]),nominal['missed_percent'])
    base['profiles']=profiles
    t2=table(datafile(ddir+'Table_2.csv'))
    rows=[q for q in t2 if float(q['radius_deg'])==1.]
    assert len(rows)==2
    for plan,record in zip(base['design']['layouts'],rows):
        assert int(record['readings'])==plan['minimum']
        for m,site in plan['settings'].items():
            for x,y in zip(site['angles_deg'],record[f"J{site['joint']}_M{m}_deg"].split(),strict=True):
                verified(x,y)
        verified(record['retention'],plan['retained_lower'])
    sub='Supplement/display/Figure_S33/'
    intervals=[r for r in table(datafile(sub+'b.csv')) if float(r['radius'])==1.]
    assert len(intervals)==2 and all(float(t['section'])==18 for t in intervals)
    bounds=[max(float(r['lower'])for r in intervals),min(float(r['upper'])for r in intervals)]
    assert bounds==base['design']['open_bounds_deg']
    result=table(datafile(sub+'f.csv'))
    for idx,n in [(3,6),(2,5)]:
        k,=[r for r in result if int(r['row'])==idx and float(r['left_deg'])<=1<=float(r['right_deg'])]
        assert int(k['minimum_count'])==n
    ed=datafile('Simulation/cases/aligned/F04_R07/ed.dat').read_text(encoding='utf-8-sig').splitlines()
    descr={}
    for k in ['NumBl','TipRad','HubRad','Twr2Shft','TowerHt','TowerBsHt','OverHang','ShftTilt','PreCone(1)']:
        descr[k],=[float(line.split()[0])for line in ed if len(line.split())>1 and line.split()[1]==k]
    props=datafile('Simulation/common/ad.dat').read_text(encoding='utf-8-sig').split('TwrElev')[1].split('======')[0]
    descr['tower']=[list(map(float,r.split()[:2]))for r in props.splitlines()[2:]if r.strip()]
    blade=datafile('Simulation/common/adblade.dat').read_text(encoding='utf-8-sig').splitlines()
    descr['blade']=[list(map(float,r.split()[:6]))for r in blade[6:]if r.strip()]
    assert len(descr['tower'])==11 and len(descr['blade'])==50
    assert descr['tower'][0][0]==descr['TowerBsHt']==30.
    assert descr['tower'][-1][0]==descr['TowerHt'] and descr['NumBl']==3.
    assert abs(descr['blade'][-1][0]+descr['HubRad']-descr['TipRad'])<.001
    base['turbine']=descr
    return base,ledger

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    u=Path(sys.argv[1]).resolve()
    out=Path(sys.argv[2]).resolve()
    out.mkdir(exist_ok=True,parents=True)
    evidence,log=collect(u)
    print(len(log),'input files,',len(evidence['projection']['segments']),'original centreline segments,',len(evidence['profiles']['58'])*2,'dynamic ordinates')
    print('Maximum line deviation (m)',evidence['projection']['max_axis_error_m'])
    print(evidence['annual_air'])
    print(evidence['design'])
    template=u/'Data and Code/Graphical Abstract/interval.xml'
    fixed=et.fromstring(template.read_bytes())
    def tokens(root):
        return ''.join(r.text for r in root.findall('.//{http://schemas.openxmlformats.org/officeDocument/2006/math}t'))
    assert all(item in tokens(fixed) for item in ('356.555°','356.625°'))
    if (u/'Graphical_Abstract.pptx').is_file():
        with zipfile.ZipFile(u/'Graphical_Abstract.pptx')as arc:
            root=et.fromstring(arc.read('ppt/slides/slide1.xml'))
            eq,=root.findall('.//{*}AlternateContent')
            assert tokens(eq).replace(' ','')==tokens(fixed).replace(' ','')
    (out/'interval.xml').write_bytes(template.read_bytes())
    for name,obj in [('drawing_data',evidence)]:
        (out/(name+'.json')).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+'\n',encoding='utf-8',newline='\n')
