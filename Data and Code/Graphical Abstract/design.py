from native import *
from structure import jacket,turbine
from chart import chart_object

def compare(c,d):
    cx,cy=850,344
    unit,origin=19.2,57
    rim=origin+7.1*unit
    c.start('Local angular grid and radial damage scale')
    for tick in (1.5,3,4.5,6):
        c.dot('Annual damage contour '+str(tick),cx,cy,origin+unit*tick,None,'BDD1DA',1.12)
    for t in range(0,360,30):
        start=at(cx,cy,origin,t);end=at(cx,cy,rim,t)
        c.line('Local angle '+str(t),*start,*end,'B4CAD4'if t%90==0 else 'DCE6EC',1.2,dash='dash'if t%90 else None)
    for i in range(64):
        angle=i*360/64
        c.line('Angular sample',*at(cx,cy,rim+2.4,angle),*at(cx,cy,rim+(11 if i%8==0 else 6.5),angle),'698B9C' if i%8==0 else 'AFC9D5',1.75 if i%8==0 else 1.3)
    c.dot('Outer guide',cx,cy,rim,None,'C3D8DF',1.2)
    c.close()
    chart_object(c,d,cx,cy,unit,origin,211)
    c.start('Local angular reference and scale')
    c.dot('Zero of the radial scale',cx,cy,origin,WHT,INK,2.3)
    c.dot('Section bore',cx,cy,origin*.96,WHT,'B6C9CE',1)
    c.label('Number of orientations',str(d['angles']),cx,cy-13,88,34,INK,True)
    c.label('Local angular sampling','angles',cx,cy+17,95,23,SLATE)
    c.label('Right reference','0°',cx+234,cy-1,43,22,MUTED)
    c.label('Left reference','180°',cx-257,cy-1,64,22,MUTED)
    c.label('Upper reference','90°',cx,cy-216,65,22,MUTED)
    c.label('Lower reference','270°',cx,cy+214,68,22,MUTED)
    for tick in (0,3,6):
        a,b=at(cx,cy,origin+unit*tick-1,322)
        c.dot('Scale label clearance',a,b,10.25,WHT)
        c.label('Radial scale '+str(tick),str(tick),a,b-.35,20,20.2,SLATE,True)

    for m,tx,mode in [(58,616,'Dynamic peak'),(36,1088,'Static choice')]:
        _,angle,dm,_=max(d['profiles'][str(m)],key=lambda r:r[2])
        h=HUES[m]
        xp,yp=at(cx,cy,origin+dm*unit,angle)
        c.start('Peak at M%d'%m)
        c.site('Legend key M%d'%m,m,tx-39,140,8.7,h,None)
        c.label('Brace M%d'%m,'M%d'%m,tx+11,138,87,29,h,True)
        c.label(mode,mode,tx,172,186,25.6,INK)
        c.label('Damage M%d'%m,f'{dm:.4f}',tx,213,164,40,h,True)
        c.label('Peak angle M%d'%m,f'{angle:g}°',tx,253,159,24.6,SLATE)
        if m==58:
            pts=[(tx,275),(tx,292),(xp-8,yp-10)]
        else:
            pts=[(tx,275),(tx,292),(xp+53,yp),(xp+10,yp)]
        c.path('Leader to the M%d point'%m,pts,stroke=h,width=2.05)
    c.start('Missed annual damage')
    loss=d['annual_air']['missed_percent']
    c.label('Fraction missed',f'{loss:.4f}%',cx+53,615,330,63,O,True,'r')
    c.label('Loss descriptor','missed',cx+71,618,176,47,INK,True,'l')
    c.label('Loss mechanism','Loss from brace-end selection alone',cx,675,612,28,INK)
    c.close()

def sleeve(c,x,y,r,col):

    dx=-17;dy=15;a0=math.degrees(math.atan2(-dy,dx))
    def pos(deg,f=1,frac=0):
        return at(x+frac*dx,y+frac*dy,f*r,deg)
    c.dot('Back edge',x+dx,y+dy,r,'ACC6D1','87A6B7',1.1)

    controls=[(0.,'668699'),(.17,'ABC7D3'),(.33,'51778C'),(.47,'214761'),(.62,'4C7287'),(.78,'C6DCE5'),(.86,'E8F2F5'),(1.,'58798B')]
    K=42
    for k in range(K):
        start=k/K;finish=(k+1)/K
        x1,c1=max((v,t)for v,t in controls if v<=start)
        x2,c2=min((v,t)for v,t in controls if v>start)
        color=mix(c1,c2,(start-x1)/(x2-x1))
        a=a0-90+start*180;b=a0-90+finish*180
        c.blob('Wall shading',[pos(a,1,1),pos(b,1,1),pos(b),pos(a)],color,color,.45)
    c.dot('Outer surface',x,y,r,mix(col,WHT,.59),col,2.1)
    c.dot('Inner surface',x,y,.96*r,'F5F9FA',mix(col,WHT,.23),1.3)
    c.path('Bore thickness',[pos(t,.930)for t in range(-43,137,3)],stroke='DAE7EE',width=2.3)

def circles(c,d):
    plan=d['design']['layouts'][1]
    cy,r=195,72
    for m,x,label in [(36,1295,'M36'),(31,1494,'M31'),(58,1693,'M58')]:
        col=HUES[m]
        actual=plan['settings'][str(m)]['angles_deg']
        c.start('Five-point design at '+label)
        sleeve(c,x,cy,r,col)
        for ang in range(0,360,15):
            c.line('Section tick '+label,*at(x,cy,r*.948,ang),*at(x,cy,r*(.82 if ang%90==0 else .89),ang),MUTED if ang%90==0 else 'A5C1CC',1.6)
        c.line('Zero axis '+label,*at(x,cy,r*.84,180),*at(x,cy,r*.84,0),'A1B8C6',1.3,'dash')
        c.line('Downward axis '+label,*at(x,cy,r*.8,270),*at(x,cy,r*.25,90),'D4E2E8',1.15,'dash')
        for i,a in enumerate(actual):
            c.line(label+' fixed radius '+str(i+1),x,cy,*at(x,cy,r,a),col,3.15 if m!=31 else 2.15)
            c.site(label+' at '+f'{a:g} degrees',m,*at(x,cy,r,a),8.7 if m!=31 else 5.65,col,WHT,1.5)
        c.dot(label+' centre',x,cy,5.2,WHT,col,2.35)
        c.dot(label+' origin',x,cy,1.65,col)
        c.label(label+' name',label,x,cy-31,74,26,col,True)
        c.label(label+' setting',', '.join(f'{a:g}°'for a in actual),x-7,cy+r+39,217 if m==31 else 145,24.5 if m==31 else 26.5,col,True)
    c.close()

def precision(c,d):
    grid=d['design'];minimum=[a['minimum']for a in grid['layouts']]
    lo,hi=grid['open_bounds_deg']
    lt,rt=grid['layouts'][0]['settings']['36']['angles_deg']
    selected,=grid['layouts'][1]['settings']['36']['angles_deg']
    cx=1486;left=cx-227;span=454;line=450
    def xx(a):return left+span*(a-lt)/(rt-lt)
    c.start('M36 setting precision')
    c.label('M36 constraint','Single M36 centre · ±1° per point',cx,353,566,27.8,INK,True)
    c.rect('Necessary open interval',xx(lo),line-20,xx(hi)-xx(lo),42,'C2EDE3')
    for z in [lo,hi]:
        c.line('Excluded boundary',xx(z),line-20,xx(z),line+22,G,1.6,'dash')
    c.line('Local M36 ruler',xx(lt)-24,line,xx(rt)+24,line,SLATE,2.25)
    for i in range(11):
        a=lt+i*(rt-lt)/10
        c.line('Tenth of a degree',xx(a),line-9,xx(a),line+9,SLATE,2.15)
    for a in (lt,rt,selected):
        tint=O if a==selected else SLATE
        c.dot('M36 centre '+f'{a:g}',xx(a),line,8 if a==selected else 7.2,tint if a==selected else WHT,tint if a!=selected else WHT,2.6)
        c.label('M36 setting '+f'{a:g}',f'{a:g}°',xx(a),line+41,128,30 if a==selected else 27,tint,True)
    c.add_math(cx,397,472,43,32.5,INK)
    c.start('Required number of fixed points')
    l,r=cx-163,cx+148
    for plan,mid in zip(grid['layouts'],[l+14,r+1]):
        order=[int(m)for m in ['36','31','58']for a in plan['settings'][m]['angles_deg']]
        steps=[0.]
        for a,b in zip(order,order[1:]):
            steps.append(steps[-1]+(36 if a!=b else 23.5))
        for h,(m,dx)in enumerate(zip(order,steps)):
            c.site('M'+str(m)+' in the '+str(plan['minimum'])+' point layout',m,mid+dx-steps[-1]/2,547,8.2,HUES[m],None)

    c.label('Whole-degree minimum',str(minimum[0]),l-61,608,94,78,INK,True)
    c.label('Whole-degree count','fixed points',l-23,615,182,30.5,INK,True,'l')
    c.label('Fractional minimum',str(minimum[1]),r-81,608,88,78,G,True)
    c.label('Fractional count','fixed points',r-43,615,182,30.5,G,True,'l')
    c.line('One precise setting replaces two',cx-24,612,cx+27,612,G,5.7,arrow=True)
    c.label('Coarse choice','1° grid',l+17,674,198,27,SLATE)
    c.label('Finer choice','0.1° grid on M36',r+3,674,257,27,G,True)
    c.close()
def content(c,d):
    c.start('Study and comparison conditions')
    c.label('Structure label','15 MW offshore turbine',280,39,526,36,INK,True)
    c.label('Aligned simulations','11 aligned wind and wave states · 33 simulations',280,83,542,25.8,SLATE)
    c.label('Annual assessment','Dynamic annual fatigue damage',855,39,572,36,INK,True)
    c.label('Scoring conditions','In air · Equal exposure within each state',855,83,607,25.8,SLATE)
    c.label('Joint target','Retain 99.9% of the continuous peak',1488,39,592,36,INK,True)
    c.label('Coverage conditions','Both models · 3 fatigue curves · All within-state splits',1488,83,606,25.8,SLATE)
    c.line('Structure to damage',502,42,577,42,G,3.25,arrow=True)
    c.line('Damage to layout',1124,42,1188,42,G,3.25,arrow=True)
    c.close()
    turbine(c,d);jacket(c,d)
    c.label('Jacket and sample size','Three-leg jacket · 60 brace ends',280,675,513,28,INK)
    compare(c,d);circles(c,d);precision(c,d)

NOTES="""Bounding missed fatigue damage at fixed locations in offshore wind turbine jackets
Sources and interpretation
Main paper, Figs. 1 and 2(a). The offshore turbine and enlarged jacket use different scales. The tower and blade outlines use OpenFAST dimensions. The 63 members follow the editable projection in Supplementary Fig. S30(a). Dashed links represent the rigid interface. Springs represent compliant foundations.
Main paper, Fig. 4(a–c,e) and Table 1. Both profiles show dynamic annual damage in air. The inner ring is zero. Each brace end has 64 local angles. The 33 aligned simulations have equal weight within each of 11 wind and wave states. Static transfer selects J6 on M36. Both transfer models give 354.375° there. The orange value is the dynamic damage at the location selected by static transfer. Selection of that end accounts for the full loss relative to the dynamic peak at J14 on M58.
Main paper, Fig. 8, Eq. (23) and Table 2. Supplementary Figs. S30 and S33(b,c,e,f). Rainflow bounds apply to continuous circumferences under both transfer models and every split of each fixed state total. The fatigue curves describe air, cathodic protection and free corrosion. Independent errors of up to one degree remain fixed across records. The error intervals may overlap. The minimum is six points on a whole-degree grid. For a five-point layout, the sole M36 centre c must lie in the open interval. A centre of 356.6° replaces 356° and 357° at the same tolerance. The M31 and M58 settings stay fixed. The zero-angle directions point towards J9 on M36, J5 on M31 and J11 on M58.
Reference models
Mroczek, Arwade and Lackner (2023). Wind Energy Science 8, 807–817. https://doi.org/10.5194/wes-8-807-2023
Gaertner et al. (2020). NREL/TP-5000-75698. https://doi.org/10.2172/1603478"""

if __name__=='__main__':
    base,data,folder=map(Path,sys.argv[1:4])
    folder.mkdir(parents=True,exist_ok=True)
    doc=Canvas(base)
    content(doc,json.loads(data.read_text(encoding='utf-8-sig')))
    doc.save(folder/'layout.pptx',NOTES)
    print('Slide objects',len(doc.s.shapes),'textbox entries',len(doc.txt),'arrows',len(doc.arrow_names))
