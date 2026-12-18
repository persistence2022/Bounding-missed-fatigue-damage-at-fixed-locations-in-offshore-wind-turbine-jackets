from native import *
from structure import turbine,tube_frame
import argparse

T='007C68';RED='AD365A';DIM='476779';AQUA='C5EAE7';GRID='B4CDD8';HAIR='96B3C2';FAINT='E7F2F6'
FLOW='24647A';TINT='CDEAF4'
def text(c,name,t,x,y,w,size=33,col=INK,b=False,align='c'):
    return c.label(name,t,x,y,w,size,col,b,align)
def arrow(c,n,x,y,u,v,col=FLOW,wt=4.7,dash=None):
    c.line(n,x,y,u,v,col,wt,dash,arrow=True)
def label(c,key,v,x,y,w,col=INK,size=34):
    return text(c,key,v,x,y,w,size,col,True)
def head(c,key,title,x,y,w):
    c.start('Section '+key)
    text(c,'Panel '+key,'('+key+')',x,y,62,43,T,True,'l')
    text(c,'Topic '+key,title,x+72,y,w-72,41,INK,True,'l')
    c.close()
def rim(c,tag,x,y,r,col=FLOW):
    c.dot(tag+' outside',x,y,r,FAINT,col,3.25)
    c.dot(tag+' bore',x,y,r*.868,WHT,'8FB1C4',1.9)
def line(c,name,x,y,a,b,tone=GRID,w=1.65,style=None):
    c.line(name,x,y,a,b,tone,w,style)
def arc(c,tag,x,y,r,start,end,col,width=3):
    num=max(8,round(abs(end-start)*.8))
    c.path(tag,[at(x,y,r,start+j*(end-start)/num)for j in range(num+1)],stroke=col,width=width)
def a_panel(c,d):
    head(c,'a','Paired loads and signed stresses',22,31,784)
    k=len(d['states']);n=d['records']
    text(c,'Operating conditions',f'OpenFAST   ·   {k} states   ·   {n} aligned runs   ·   600 s per record',1770,34,1010,33,DIM,False,'r')
    turbine(c,d['rotor'])
    c.start('Enlargement guides')
    line(c,'Upper zoom',132,222,242,68,'80A7B9',1.9,'dash')
    line(c,'Lower zoom',132,288,229,295,'80A7B9',1.9,'dash')
    c.path('Jacket extent',[(129,222),(139,222),(139,288),(129,288)],stroke=SLATE,width=2)
    tube_frame(c,d['frames'],'jacket',279,175,.90)
    label(c,'Turbine and solver','15 MW turbine',193,318,349,INK,35)
    c.start('Paired transfer from the same run')
    line(c,'Coupled response',362,171,405,171,FLOW,3.8)
    c.dot('Branch node',405,171,6.5,FLOW)
    for y,a,b,tone in [(109,'Member actions','Dynamic recovery',B),(237,'Interface loads','Static transfer',O)]:
        line(c,'Split for '+a,405,171,405,y,FLOW,3.8)
        arrow(c,'Input to '+a,405,y,448,y,tone)
        label(c,'Response '+a,a,600,y-15,301,tone,35)
        text(c,'Source of '+a,b,600,y+23,303,33,SLATE)
        line(c,'Coefficients from '+a,745,y,793,y,tone,3.65)
        line(c,'Projection toward '+a,793,y,793,171,tone,3.65)
    arrow(c,'Signed recovery',793,171,860,171)
    c.close()
    c.start('Local material point and circumferential grid')
    x,y,r=972,172,84
    rim(c,'Section',x,y,r)
    for j in range(64):
        a=j*360/64
        c.line('Uniform station',*at(x,y,r*.885,a),*at(x,y,r*(1.10 if j%8==0 else 1.02),a),FLOW if j%8==0 else '76A7BA',2.5 if j%8==0 else 1.55)
    c.line('Azimuth reference',x,y,x+r+15,y,HAIR,1.9,'dash')
    c.line('M58 local radius',x,y,*at(x,y,r,185.625),B,4.1)
    c.dot('Section centre',x,y,6,INK,WHT,1.5)
    c.site('M58 bearing',58,*at(x,y,r,185.625),10.5,B,WHT,2.4)
    arc(c,'Azimuth at M58',x,y,45,0,185.625,B,2.6)
    text(c,'Brace end count','60 brace ends',x,285,273,33,INK,True)
    text(c,'Circumferential grid','64 angles per end',x,323,315,32.7,DIM)
    arrow(c,'One point at a time',1083,171,1143,171)
    c.close()
    c.start('Two recorded stress histories at J14 on M58')
    x1=1253;x2=1734;baseline=219
    text(c,'Stress units','M58  ·  MPa',x1-14,92,198,32.3,DIM,False,'r')
    for key,n0,off,color,style in [(1,'Dynamic',1282,B,None),(2,'Static',1550,O,'dash')]:
        line(c,'Key '+n0,off,91,off+65,91,color,4.8,style)
        text(c,n0+' labels',n0,off+79,90,147,33.5,color,True,'l')
    for level in (60,0,-40):
        y=baseline-level*1.55
        line(c,'Stress grid',x1,y,x2,y,HAIR if level==0 else GRID,1.8)
        text(c,'Stress tick',str(level).replace('-','−'),x1-14,y,70,32,DIM,False,'r')
    for sec in (100,102,104):
        x=x1+(x2-x1)*(sec-100)/4
        line(c,'Trace time',x,119,x,289,GRID,1.4)
        text(c,'Trace time value',str(sec)+' s',x,318,112,32.8,DIM)
    for k,key,col,wd,ls in [(1,'Dynamic',B,4.38,None),(2,'Static',O,4.15,'dash')]:
        coords=[(x1+(x2-x1)*(t[0]-100)/4,baseline-t[k]*1.55)for t in d['samples']]
        c.path(key+' centred stress at M58',coords,stroke=col,width=wd,dash=ls)
    c.close()
    c.start('Parallel comparisons of the stress histories')
    line(c,'Paired input branch',1395,297,1395,359,FLOW,3.45)
    line(c,'Direct and bounded counts',436,359,1395,359,FLOW,3.45)
    c.dot('Annual analysis tap',1335,359,6.1,FLOW)
    for name,x in [('Screening',436),('Annual comparison',1335)]:
        arrow(c,'To '+name,x,359,x,397,FLOW,4.35)
    line(c,'Separation of branches',886,404,886,918,GRID,2.4)
    c.close()

def b_panel(c,d):
    head(c,'b','Rainflow bounds and screening',22,425,848)
    c.start('Four directions bound intervening angles')
    x,y,r=125,552,69
    rim(c,'Initial grid',x,y,r)
    c.blob('Test arc',[(x,y)]+[at(x,y,r*1.08,t)for t in range(0,91)],'D0EDE8')
    arc(c,'Interpolated sector',x,y,r,0,90,T,5.5)
    for a in range(0,360,90):
        c.line('Cardinal axis',x,y,*at(x,y,r,a),SLATE,2.65)
        c.dot('Initial count',*at(x,y,r,a),9.3,INK,WHT,1.9)
    c.dot('Section centre for bounds',x,y,5.5,INK)
    c.line('Uncounted angle',x,y,*at(x,y,r,36),T,2.8,'dash')
    c.dot('Point to be screened',*at(x,y,r,36),9.1,WHT,T,4)
    text(c,'Starting counts','4 anchors',x,674,221,33,INK,True)
    arrow(c,'Exact anchor counts',221,547,268,547)
    c.start('Constructed rainflow excursion')
    c.path('Initial excursion',[(294,606),(316,606),(378,490),(440,606),(462,606)],stroke=B,width=4.5)
    line(c,'Excursion origin',285,607,488,607,SLATE,2.3)
    c.dot('Peak to half cycles',378,490,8.8,B,WHT,2)
    c.dot('Residual cycle start',316,606,6,B)
    c.dot('Residual cycle end',440,606,6,B)
    line(c,'Peak range',393,490,454,490,HAIR,2,'dash')
    c.line('Range of the excursion',454,492,454,603,O,3.05,arrow=True,both=True)
    text(c,'Dimensionless range','2',472,541,33,33,O,True)
    text(c,'Rainflow input','2 half cycles',377,674,232,33,INK,True)
    arrow(c,'Bound from cycle ranges',496,547,539,547)
    c.start('Range envelopes and common mixture')
    x0=569;base=610
    c.path('Spectrum axes',[(x0,471),(x0,base),(841,base)],stroke=SLATE,width=2.15)
    for k,key,col,st in [(2,'Mixture',T,'dash'),(1,'Bound',INK,None)]:
        pts=[(x0+v[0]*43,base-v[k]*3.19)for v in d['mixture']]
        c.path(key+' at one range',pts,stroke=col,width=4.4,dash=st)
        c.dot(key+' score at the knee',*pts[1],7.7,col,WHT,2)
    line(c,'Knee abscissa',741,517,741,609,HAIR,2.1,'dash')
    text(c,'Mixture cost','40',825,458,58,32.4,T,True)
    text(c,'Bound cost','32',825,535,58,32.4,INK,True)
    text(c,'Range statistic','Squared knee range',700,674,338,32.5,INK,True)
    text(c,'Zero range','0',569,632,40,32,DIM)
    text(c,'Knee location','4',741,632,46,32,DIM)
    c.close()
    c.start('A shared mixture is tested for every record')
    line(c,'Pass spectra to the test',699,697,699,713,FLOW,3.5)
    line(c,'Return to the common test',699,713,254,713,FLOW,3.5)
    arrow(c,'Evaluate shared weights',254,713,254,750,FLOW,4.1)
    label(c,'Shared weights','One mixture above',247,788,423,INK,37.7)
    text(c,'Strict comparison','all record bounds?',247,835,421,36.2,INK,True)
    line(c,'Test decision',427,812,492,812,FLOW,3.8)
    c.dot('Decision fork',492,812,6,FLOW)
    for y,hue,word,act in [(757,T,'Yes','Exclude point'),(869,RED,'No','Count directly')]:
        line(c,'Outcome for '+word,492,812,492,y,hue,3.65)
        arrow(c,'Decision '+word,492,y,555,y,hue)
        text(c,'Branch '+word,word,530,y-27,80,32.2,hue,True)
        text(c,'Action '+word,act,583,y,282,36,hue,True,'l')
    c.close()
def c_panel(c,d):
    head(c,'c','Annual ranking and cycle effects',916,425,865)
    c.start('Weight the records at each point')
    label(c,'State weights','State weights',1104,486,293,INK,34)
    x0=967;yb=622
    for val,txt in [(0,'0'),(.15,'15%')]:
        yy=yb-val*687
        line(c,'State probability axis',x0,yy,1249,yy,HAIR if val==0 else GRID,2)
        text(c,'Probability',txt,x0-9,yy,76,32.2,DIM,False,'r')
    for j,(v,prob)in enumerate(d['states']):
        px=x0+5+j*25.3;ht=prob*687
        c.rect(f'Exposure at {v:g} metres per second',px,yb-ht,19.8,ht,FLOW)
    text(c,'Wind state domain','4 to 24 m/s',1104,659,293,32.2,DIM)
    arrow(c,'Accumulate before selection',1267,561,1316,561)
    c.start('Annual damage before maximisation')
    label(c,'Damage axis','Annual damage in air',1562,486,406,INK,34)
    base=622
    for level in [0,7]:
        yy=base-level*14.65
        line(c,'Damage level',1381,yy,1770,yy,HAIR if level==0 else GRID,2)
        text(c,'Annual scale',str(level),1365,yy,37,32.2,DIM,False,'r')
    for rec,x in zip(d['sites'],[1442,1572,1702]):
        m=rec['member']
        for i,(kind,col)in enumerate([('static',O),('dynamic',B)]):
            h=rec[kind]*14.65
            c.rect(f'Annual {kind} field at M{m}',x-41+i*44,base-h,38,h,col)
        text(c,'Scored at M'+str(m),'M'+str(m),x,659,112,32.6,INK,True)
    c.close()
    c.start('Two distinct comparisons of the same fixed points')
    line(c,'Pass annual histories',1566,686,1566,706,FLOW,3.4)
    line(c,'Parallel comparisons',1116,706,1566,706,FLOW,3.4)
    for name,x in [('loss',1116),('reflection',1566)]:
        arrow(c,'To '+name,x,703,x,738,FLOW,4.1)
    line(c,'Separate controls',1336,749,1336,904,GRID,1.8)
    c.start('Static selection scored with the dynamic field')
    label(c,'Cross scoring','Score static choice',1116,770,367,INK,35.6)
    for i,(name,ratio,tone)in enumerate([('M58',1,B),('M36',1-d['loss'],B)]):
        yy=810+i*34
        text(c,'Evaluated '+name,name,1000,yy,90,32.2,B if i==0 else O,True,'r')
        c.rect('Reference for '+name,1015,yy-10,286,21,FAINT)
        c.rect('Dynamic score at '+name,1015,yy-10,286*ratio,21,tone)
    text(c,'Selection loss',f"{100*d['loss']:.4f}% missed",1116,890,403,36.8,RED,True)
    c.start('Projection and RMS-matched reflection')
    label(c,'Control name','Residual reflection',1561,770,428,INK,35.6)
    xx=1365;last=1538;yy=839;shift=40
    arrow(c,'Weighted projection',xx,yy,last,yy,T,3.8)
    for i,hue in [(-1,B),(1,RED)]:
        arrow(c,'Dynamic vector'if i<0 else'Reflected vector',xx,yy,last,yy+i*shift,hue,4.18,None if i<0 else 'dash')
    line(c,'Residual direction',last,yy-shift,last,yy+shift,SLATE,1.6,'dash')
    c.path('Orthogonality',[(last-13,yy),(last-13,yy-13),(last,yy-13)],stroke=DIM,width=1.65)
    c.dot('Common origin',xx,yy,5.9,INK)
    text(c,'RMS matching','Match RMS',1666,820,207,32.6,DIM)
    text(c,'Rank change from M58','M58',1571,870,75,32.4,B,True,'l')
    arrow(c,'Peak changes brace end',1648,870,1692,870,RED,3.9)
    text(c,'Rank change onto M31','M31',1700,870,81,32.4,T,True,'l')
    c.close()

def sleeve(c,x,y,r,col):

    dx=-17;dy=15;a0=math.degrees(math.atan2(-dy,dx))
    def pos(deg,f=1,frac=0):
        return at(x+frac*dx,y+frac*dy,f*r,deg)
    c.dot('Back edge',x+dx,y+dy,r,'ACC6D1','87A6B7',1.1)

    controls=[(0.,'668699'),(.17,'ABC7D3'),(.33,'51778C'),(.47,'214761'),(.62,'4C7287'),(.78,'C6DCE5'),(.86,'E8F2F5'),(1.,'58798B')]
    K=26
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


def d_panel(c,d):
    c.start('From record damage to annual guarantees')
    line(c,'Top of design',23,933,1777,933,GRID,2.3)
    line(c,'Lower rule',23,1313,1777,1313,GRID,2.3)
    c.close()
    head(c,'d','Coverage on continuous arcs',22,968,740)
    text(c,'Scope of the guarantee','Both maps   ·   Three fatigue curves   ·   Independent errors up to 1°',1773,968,1030,33,DIM,False,'r')
    c.start('Three realisations share a fixed state total')
    label(c,'Weight domain','Vary record shares',175,1028,342,INK,34.5)
    pts=[(176,1070),(85,1220),(267,1220)]
    c.blob('Simplex of annual weights',pts,'DFEFF3',FLOW,3.1)
    for k,(x,y)in enumerate(pts):
        opposite=[v for i,v in enumerate(pts)if i!=k]
        line(c,'Simplex median',x,y,(opposite[0][0]+opposite[1][0])*.5,(opposite[0][1]+opposite[1][1])*.5,'7A9AAA',2.25,'dash')
        c.dot('All weight on one record',x,y,9.3,INK)
    for x,y,k in [(234,1070,7),(51,1182,8),(302,1182,9)]:
        text(c,'Realisation '+str(k),'R0'+str(k),x,y,75,32,DIM)
    c.dot('Reference equal shares',176,1170,12.5,RED,WHT,2.6)
    text(c,'State totals','Fixed state totals',173,1270,341,32.5,DIM)
    arrow(c,'Apply to all shares',312,1132,376,1132)
    c.start('Half arcs and adaptive subdivision')
    label(c,'Continuous bound','Half-arc bounds',518,1028,328,INK,35)
    x,y,r=480,1161,77
    rim(c,'Unsampled locations',x,y,r)
    for i in range(8):
        c.dot('Grid starting location',*at(x,y,r,i*45),7.35,INK,WHT,1.65)

    a,b=0,45
    c.blob('Upper and lower arc bounds',[at(x,y,j,k)for j,seq in [(101,range(a,b+1)),(148,range(b,a-1,-1))]for k in seq],'D5EFEA')
    for t in [0,45]:
        c.line('Bounded arc limits',x,y,*at(x,y,160,t),SLATE,2,'dash')
    arc(c,'Coarse interval',x,y,r,a,b,T,5.1)
    for z in [r,101,148]:
        if z!=r:arc(c,'Half-arc limit',x,y,z,a,b,T,2.45)
        steps=1 if z==r else (2 if z==101 else 4)
        for i in range(steps+1):
            t=a+(b-a)*i/steps
            c.dot('Refined vertex',*at(x,y,z,t),7.1,T,WHT,1.8)
    for i in range(1,4):
        c.line('Bisection',*at(x,y,103,i*45/4),*at(x,y,140,i*45/4),T,1.4,'dash')
    text(c,'Subdivision rule','Refine critical arcs',522,1270,370,32.5,DIM)
    c.line('Outcome split',650,1143,700,1143,FLOW,3.7)
    c.dot('Coverage fork',700,1143,6,FLOW)
    c.close()
    c.start('Necessary and sufficient counts for the continuous target')
    label(c,'Continuous design target','99.9% retention',925,1028,353,INK,35)
    for i,yy in enumerate([1101,1209]):
        line(c,'Simultaneous tests',700,1143,700,yy,FLOW,3.75)
        arrow(c,'Region test' if i==0 else 'Coverage programme',700,yy,752,yy)
        text(c,'Proof step '+str(i),['Disjoint regions','Feasible layout'][i],928,yy-22,300,33.5,INK,True)
        for j,m in enumerate([36,31,31,31,58]):
            cx=817+55*j;col=HUES[m]
            if i==0:
                c.ellipse('Separate admissible region',cx,yy+18,20.5,13.2,mix(col,'FFFFFF',.84),col,2.6)
            else:c.site('One reading per region',m,cx,yy+18,10.8,col,None)
        line(c,'Cardinality evidence',1091,yy,1143,yy,FLOW,3.8)
        line(c,'Joint cardinality evidence',1143,yy,1143,1143,FLOW,3.8)
    c.dot('Matching counts',1143,1143,6.3,T)
    arrow(c,'Construct the minimum layout',1143,1143,1210,1143,T,5.5)
    text(c,'Coverage programme','Minimax LP',927,1270,272,32.5,DIM)
    c.close()
    plan=d['design'][1]
    label(c,'Five locations','5 points at exact angles',1509,1028,552,INK,35)
    for m,x in [(36,1319),(31,1510),(58,1700)]:
        y=1137;r=72
        col=HUES[m]
        c.start('Exact placement on M'+str(m))
        sleeve(c,x,y,r,col)
        for deg in (0,90,180,270):
            c.line('Principal directions',*at(x,y,r*.93,deg),*at(x,y,r*.82,deg),DIM,2)
        line(c,'Azimuth zero',x-r*.82,y,x+r*.82,y,HAIR,2.1,'dash')
        for ang in plan['settings'][str(m)]:
            c.line('Point radius',x,y,*at(x,y,r,ang),col,3.15)
            c.site('M%d at %.7g deg'%(m,ang),m,*at(x,y,r,ang),6.65 if m==31 else 9.8,col,WHT,1.55)
        c.dot('Bore centre',x,y,5.4,WHT,col,2.65)
        text(c,'Selected member','M'+str(m),x-3,1267,124,33.8,col,True)
    c.close()
def e_panel(c,d):
    head(c,'e','Numerical and physical checks',22,1351,846)
    text(c,'Branch scope','Grid peaks checked against exhaustive counting',1774,1350,967,32.2,DIM,False,'r')
    c.start('Counts on the full grid')

    baseline,dy,st=d['counts']
    for j,(k,col,tag)in enumerate(zip([baseline,dy,st],[INK,B,O],['Full','Dynamic','Static'])):
        yy=1422+42*j
        text(c,'Counting method '+tag,tag,28,yy,144,32.1,col,False,'l')
        c.rect('Count background',160,yy-10,112,20,FAINT)
        c.rect('Number of counted histories '+str(k),160,yy-10,112*k/baseline,20,col)
        text(c,'Count value',format(k,','),390,yy,119,32.1,col,True,'r')
    text(c,'Counts scope','Rainflow counts',197,1548,380,32.8,INK,True)
    c.close()
    tube_frame(c,d['frames'],'other',500,1473,.685)
    c.start('Geometry check')
    text(c,'Secondary frame','Four-leg frame',588,1430,276,34,INK,True,'l')
    text(c,'Secondary loads','Prescribed loads',588,1476,278,32.6,DIM,False,'l')
    text(c,'Secondary sample','128 brace ends',588,1521,287,32.6,DIM,False,'l')
    tube_frame(c,d['frames'],'joint',981,1471,1.57)
    c.start('Joint-level check')
    text(c,'Shell section','J6 joint shell',1065,1430,217,34,INK,True,'l')
    text(c,'Shell observable','Surface stress',1065,1476,232,32.6,DIM,False,'l')
    text(c,'Balance check','Six cuts',1065,1521,248,32.6,DIM,False,'l')
    c.close()
    c.start('Measured bending histories on the AV-7 tower')
    x,y,r=1404,1475,78
    for rr in (.5,1):c.dot('Reference circle',x,y,r*rr,None,GRID,1.75)
    for t in (0,90):c.line('Polar diameters',*at(x,y,r+4,t),*at(x,y,r+4,t+180),HAIR,1.6,'dash')
    c.path('Normalised cubic sum from 475 observed records',[at(x,y,r*v,a)for a,v in d['tower']+[d['tower'][0]]],color='CFEEE9',stroke=T,width=3.5,loop=True)
    c.dot('Angular origin',x,y,4.9,INK)
    text(c,'Tower check','AV-7 tower',1511,1430,251,34,INK,True,'l')
    text(c,'Tower histories','475 records',1511,1476,251,32.6,DIM,False,'l')
    text(c,'Cubic statistic','Cubic sums',1511,1521,248,32.6,DIM,False,'l')
    c.close()

SOURCE_NOTES="""Sources for the workflow
(a) Fig. 2(a) and Section 2.1. The three-leg jacket uses the projected member axes and support conditions. The rotor and tower follow the OpenFAST geometry. The blue diamond identifies J14 on M58. Each curve contains 401 stress samples from 100 to 104 s at 185.625 degrees in R07 at 12 m/s. Centring uses the full retained record.
(b) Section 2.3 and Supplementary Section S4. In the dimensionless example, reference counts of 2 and 0.5 at range 2 exchange roles between records. Their equal mixture scores 40 against 32 at squared knee range 4. The common mixture must clear each positive bound vertex in every record.
(c) Figs. 4 and 5. Equal within-state shares in air. J6 on M36 at 354.375 degrees, J22 on M31 at 303.75 degrees and J14 on M58 at 185.625 degrees. Both horizontal bars use dynamic scores. The vectors illustrate reflection about the static response space before local amplitude matching.
(d) Fig. 8, Table 2 and Fig. S30. Triangle vertices allocate the full state weight to one record. The red dot denotes equal shares. The arcs and disjoint regions are schematic. The end views use exact angles for 99.9% retention. With independent errors up to one degree, six integer settings or five with M36 at 356.6 degrees suffice.
(e) Figs. 2(b,d), 6 and S42. Full and screened counts per map. Six prescribed histories on the four-leg frame. The J6 cut view highlights M26. The tower profile gives cubic range sums from 475 measured records normalized by their maximum over 64 directions.
Gaertner et al. (2020). https://doi.org/10.2172/1603478
Mroczek et al. (2023). https://doi.org/10.5194/wes-8-807-2023
Ramboll (2013). INNWIND.EU 10 MW preliminary jacket design, D1.21.
Chatzi et al. (2023). https://doi.org/10.5281/zenodo.8223010"""
def make(folder,data):
    c=Canvas()
    c.rect('White vector artboard',0,0,WIDTH,HEIGHT,WHT)
    for panel in (a_panel,b_panel,c_panel,d_panel,e_panel):panel(c,data)
    c.save(folder/'layout.pptx',SOURCE_NOTES)
    print(len(c.txt),'labels,',len(c.arrow_names),'native arrows')
if __name__=='__main__':
    pp=argparse.ArgumentParser()
    pp.add_argument('folder',type=Path)
    pp.add_argument('--data',type=Path,default=Path(__file__).with_name('drawing.json'))
    args=pp.parse_args()
    args.folder.mkdir(parents=True,exist_ok=True)
    make(args.folder,json.loads(args.data.read_text('utf-8-sig')))
