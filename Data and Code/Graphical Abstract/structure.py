from native import *

def segment(c,name,a,b,w,palette,highlight=True):
    dx=b[0]-a[0];dy=b[1]-a[1];span=hypot(dx,dy)
    norm=[-dy/span,dx/span]
    if norm[0]+.45*norm[1]<0:norm=[-v for v in norm]

    bandset=[(0,1,palette[0]),(-.065,.73,palette[1]),(-.19,.32,palette[2])]
    if not highlight:bandset=bandset[:2]
    for k,(z,r,tone)in enumerate(bandset):
        ofs=z*w
        c.line(name+('' if not k else (' midtone' if k==1 else ' reflection')),
               a[0]+ofs*norm[0],a[1]+ofs*norm[1],b[0]+ofs*norm[0],b[1]+ofs*norm[1],
               tone,w*r,edge=False)
def ocean(c,cx,y,yr,rx,ry,small=False):
    if not small:
        c.ellipse('Seabed in plan',cx,yr,rx,ry,'DDE8E9','ADC3C3',1.35)
        c.ellipse('Water limit at seabed',cx,yr-4,rx,ry,'D8F0F5')
        c.rect('Water column',cx-rx,y,2*rx,yr-y-4,'E4F3F5')
        for i,shade in enumerate(['F6FBFC','F4FAFC','F1FAFC','EFF9FC','ECF8FA','E4F3F8','DDF1F6','D8F0F5']):
            c.rect('Depth plane',cx-rx,y+i*(yr-y)/8,2*rx,(yr-y)/8+.4,shade)
        c.ellipse('MSL boundary',cx,y,rx,ry,'C6EEF6','3B9AB9',1.55)
        for d in [.83,.54]:
            c.ellipse('MSL guide',cx,y,rx*d,ry*d,None,'EDFDFD',1.15)

        for v in [-.65,-.30,.30,.65]:
            t=math.sqrt(1-v*v)
            c.line('Water plane guide',cx+rx*v,y-ry*t,cx+rx*v,y+ry*t,'B5E3EB',.9)
    else:
        c.ellipse('Far edge of water',cx,y,rx,ry,'E4F6F9','72BDD3',1.4)
        c.rect('Water depth at turbine',cx-rx,y+2,rx*2,yr-y,'E6F6FA')
        c.ellipse('Base datum at turbine',cx,yr,rx,ry*.62,'D1E8EC')
        c.path('Near waterline',[at(cx,y,rx,i)[:1]+(y-ry*sin(radians(i)),)for i in range(180,361,5)],stroke='76BDCE',width=1.5)
        for i,(v,r)in enumerate([(-.2,.80),(.33,.55),(.65,.59)]):
            c.line('Surface line',cx+rx*v-14,y+ry*r,cx+rx*v+10,y+ry*r,'FFFFFF',2.1,edge=True)
def turbine(c,d):
    ed=d['turbine'];proj=d['projection']
    cx=120;sea=498;unit=1.36
    floor=sea+60*unit;interface=sea-30*unit
    c.start('Water level and enlarged detail')
    ocean(c,cx,sea,floor,82,9,True)
    c.line('Zoom from the tower base',165,450,310,132,'90ADBA',1.5,'dash')
    c.path('Tower detail bracket',[(147,450),(165,450),(165,468)],stroke='608496',width=1.65)
    c.line('Zoom from the mudline',165,588,271,636,'90ADBA',1.5,'dash')
    c.path('Jacket detail bracket',[(147,588),(165,588),(165,570)],stroke='608496',width=1.65)
    c.start('Three-leg support under the turbine')
    def q(v):return cx+unit*v[0],sea+unit*v[1]
    for m,p1,p2,od,z in proj['segments']:
        c.line('Small elevation M'+str(m),*q(p1),*q(p2),('829DAC' if z<0 else TUBE),max(1.10,od*unit),edge=True)
    for j in [1,2,3]:c.line('Small interface link',*q(proj['interface']),*q(proj['joints'][str(j)]),INK,1.4)
    for j in (16,17,18):
        px,py=q(proj['joints'][str(j)])
        c.ellipse('Small foundation head',px,py,4.7,1.6,INK)
    c.start('Tower profile from the aerodynamic model')
    def tower_pt(a,r):return cx+unit*a[1]*r,sea-unit*a[0]
    def band(pts,fn):return [fn(p)for p in pts]
    for k,(lo,hi,color)in enumerate([(-.5,.5,'1B4664'),(-.46,.30,'809DAF'),(-.415,.12,'B1CAD5'),(-.34,-.12,'E5F1F3')]):
        c.blob('Tower shell',band(ed['tower'],lambda p:tower_pt(p,lo))+band(ed['tower'][::-1],lambda p:tower_pt(p,hi)),color)
    c.ellipse('Tower flange',cx,interface,unit*5.6,2.1,'658592',INK,1)

    hub=sea-unit*(ed['TowerHt']+ed['Twr2Shft']+ed['OverHang']*sin(radians(ed['ShftTilt'])))
    view=.549
    offset=math.sqrt(1-view*view)
    hx=cx+unit*ed['OverHang']*offset
    hy=hub
    c.start('Rotor swept area and hub')
    c.ellipse('Swept tip envelope',hx,hy,ed['TipRad']*unit*view,ed['TipRad']*unit,None,'B3CDD8',1.6,'dash')
    c.blob('Nacelle silhouette',[(hx-5,hy-5.5),(hx+3,hy-8.4),(hx+17,hy-7),(hx+23,hy-4),(hx+22,hy+4.4),(hx+8,hy+7),(hx-5,hy+5)],TUBE)
    c.blob('Nacelle roof',[(hx-3,hy-5.2),(hx+4,hy-7),(hx+16,hy-6),(hx+22,hy-3.5),(hx+8,hy-.8)],'A9BFCC')
    for i,t in enumerate((16,136,256),1):
        c.start('Rotor blade '+str(i))
        z=radians(t);blade=ed['blade']
        def tip(point,f):
            span,prebend,sweep,_,twist,chord=point
            r=span+ed['HubRad']
            s=sweep+chord*cos(radians(twist))*f

            return hx+unit*(view*(r*sin(z)+s*cos(z))+offset*(prebend*.70+chord*f*.34)),hy+unit*(-r*cos(z)+s*sin(z))
        def strip(a,b):return [tip(p,a)for p in blade]+[tip(p,b)for p in reversed(blade)]
        c.blob('Full blade contour',strip(-.42,.70),'315975','193E59',1.65)
        c.blob('Leading face',strip(-.32,.37),'83A8BB')
        c.blob('Light on leading edge',strip(-.26,.05),'E3F3F6')
    c.start('Hub and tower datum')
    c.ellipse('Rotor centre',hx,hy,unit*ed['HubRad']+2.1,unit*ed['HubRad']+2.75,'20425E')
    c.ellipse('Rotor hub',hx-2.5,hy-1.6,unit*ed['HubRad'],unit*ed['HubRad']+1,'CAE0E9')
    c.ellipse('Spinner',hx-5.2,hy-2.5,3.3,3.9,'769AAC')
    c.dot('Hub highlight',hx-6,hy-4,1.9,'F3FAFF')
    c.start('Water depth')
    c.line('Depth dimension',67,sea+5,67,floor-4,'42687A',1.9,arrow=True,both=True)
    c.line('MSL tick',57,sea,78,sea,'42687A',1.3)
    c.line('Seabed tick',57,floor,78,floor,'42687A',1.3)
    c.label('Depth','60 m',120,618,138,26,SLATE,True)
    
def jacket(c,d):
    proj=d['projection'];jacket=d['jacket']
    cx,y,unit=375,284,5.16
    ry=150*sin(radians(11))
    def pt(pos):return cx+pos[0]*unit,y+pos[1]*unit
    def j(k):return pt(proj['joints'][str(k)])
    t=pt(proj['interface'])
    floor=y+60*unit*cos(radians(11))
    c.start('Enlarged water plane at mean sea level')
    ocean(c,cx,y,floor,150,ry)
    c.start('Three compliant foundation heads')
    for k in [16,18,17]:
        a,b=j(k)
        c.ellipse('Bearing at J'+str(k),a,b+1,12,3.4,'3B5C6D')
        c.path('Spring at J'+str(k),[(a,b+1.5),(a,b+7),(a-7,b+10),(a+7,b+15.5),(a-7,b+21),(a+7,b+26.5),(a,b+29.5),(a,b+35)],stroke=INK,width=2)
        c.line('Bearing base',a-14,b+35,a+14,b+35,INK,2)
        for off in [-10,-3,4,11]:c.line('Ground hatch',a+off,b+35,a+off-5.5,b+41,SLATE,1.4)
    c.start('Coupling at the tower interface')
    for k in (1,2,3):c.line(f'Rigid link to J{k}',*t,*j(k),'3C6378',2.5,'dash')
    c.dot('Tower interface',*t,6.4,INK,WHT,1.4)
    c.line('Interface guide',t[0]-8,t[1],298,t[1],'7697A9',1.25)
    c.label('Tower elevation','+30 m',292,t[1]-2,100,22.2,MUTED,False,'r')
    c.layout['enlargement']=dict(centre=[cx,y],scale=unit,origin=0,joints={str(k):j(k)for k in range(1,31)})

    for name,pred in [('Rear tubes',lambda z:z<0),('Front tubes',lambda z:z>=0)]:
        c.start(name)
        for m,a,b,dia,depth in proj['segments']:
            if m in (31,36,58) or not pred(depth):continue
            v,w,_=jacket['connectivity_and_diameter_m'][str(m)]
            if depth<0:
                pal=['69899A','9BB7C3','D4E7EF'] if m<16 else ['7595A5','B1C9D3','D7E9F0']
            else:
                pal=['10324F','395F77','9CC4D6'] if m<16 else ['10334D','3C7089','9CC6D7']
            segment(c,f'M{m} from J{v} to J{w}',pt(a),pt(b),unit*dia,pal,True)
    c.start('Three assessment braces')
    for m,a,b,dia,z in proj['segments']:
        if m in HUES:
            tint=HUES[m]
            col=[mix(tint,INK,.22),tint,mix(tint,WHT,.26)]
            segment(c,'M'+str(m)+' highlighted',pt(a),pt(b),unit*dia+2.6,col)
    for m,k,anchor,elbow,xy in [(36,6,'r',(285,337),(282,337)),(31,22,'l',(460,340),(465,340)),(58,14,'l',(474,523),(479,523))]:
        col=HUES[m];c.start('Assessment end J%d on M%d'%(k,m))
        a,b=j(k)
        c.path('Leader to J'+str(k),[(a,b),elbow,(xy[0],xy[1])],stroke=col,width=2.1)
        c.site('End marker at J'+str(k),m,a,b,10.2,border=WHT,lw=2.7)
        for n,(s,dy)in enumerate([('J'+str(k),-16),('M'+str(m),16)]):
            c.label('Joint and member '+s,s,*[xy[0]+(-3 if anchor=='r'else 3),xy[1]+dy],68,24.5 if not n else 27,col,True,anchor)
    c.close()
