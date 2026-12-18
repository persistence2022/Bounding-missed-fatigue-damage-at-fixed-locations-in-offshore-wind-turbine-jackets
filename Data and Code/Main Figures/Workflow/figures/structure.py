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
    c.ellipse('Water plane',cx,y,rx,ry,'D4F2F9','279BB9',2)
    c.rect('Water column',cx-rx,y+8,2*rx,yr-y-8,'DDF3F8')
    c.ellipse('Seabed',cx,yr,rx,7,'B2D2DA')
class View:
    def __init__(self,c,x,y,f,ox,oy):self.c=c;self.ox=ox;self.oy=oy;self.s=f;self.x=x;self.y=y
    def pt(self,x,y):return self.x+(x-self.ox)*self.s,self.y+(y-self.oy)*self.s
    def start(self,n):self.c.start(n)
    def line(self,n,x,y,xe,ye,col,w=1,dash=None,edge=False):
        self.c.line(n,*self.pt(x,y),*self.pt(xe,ye),col,max(w*self.s,1.15),dash,edge)
    def ellipse(self,n,x,y,rx,ry,col=None,outline=None,w=1,dash=None):
        self.c.ellipse(n,*self.pt(x,y),rx*self.s,ry*self.s,col,outline,max(1.2,w*self.s),dash)
    def dot(self,n,x,y,r,col=None,outline=None,w=1,dash=None):
        self.c.dot(n,*self.pt(x,y),r*self.s,col,outline,max(1,w*self.s),dash)
    def rect(self,n,x,y,w,h,c):self.c.rect(n,*self.pt(x,y),w*self.s,h*self.s,c)
    def blob(self,n,vertices,col,outline=None,w=1):self.c.blob(n,[self.pt(*v) for v in vertices],col,outline,max(w*self.s,1.2))
def turbine(base,d):
    c=View(base,109,177,.482,120,354)
    ed=d['turbine'];proj=d['projection']
    cx=120;sea=498;unit=1.36
    floor=sea+60*unit;interface=sea-30*unit
    c.start('Still water and mudline')
    ocean(c,cx,sea,floor,82,9,True)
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

def tube_frame(c,d,key,x,y,f):
    cx,cy={'jacket':(82,147),'joint':(242,69),'other':(426,145)}[key]
    def trans(a,b):return x+(a-cx)*f,y+(b-cy)*f
    if key=='jacket':
        x0,y0=trans(4,104);x1,y1=trans(160,257)
        c.start('Water and projection of the jacket')
        c.ellipse('Waterline behind',x,y0,x-x0,14,'D0F0F6','269DC1',1.5)
        for i,tone in enumerate(['F4FBFC','EFF9FB','E7F4F8','E3F3F6','DBF0F4','D3EDF2']):
            c.rect('Water column depth band',x0,y0+(y1-y0)*i/6,2*(x-x0),(y1-y0)/6+.4,tone)
        c.ellipse('Seabed in elevation',x,y1,x-x0,10,'D0E8EE')
        c.path('Still water level',[(x+(x-x0)*cos(radians(j)),y0+14*sin(radians(j)))for j in range(181)],stroke='24A6C4',width=2)
        c.path('Glint in water plane',[(x+.74*(x-x0)*cos(radians(j)),y0+9*sin(radians(j)))for j in range(360)],stroke='90D1DF',width=1.35)
    if key!='joint':
        c.start('Flexible supports' if key=='jacket'else'Fixed supports')
        for name,p,width,t in d['feet'if key=='jacket'else'bearings']:
            if isinstance(p[0],list):
                c.path(name,[trans(*a)for a in p],stroke=INK,width=1.9)
            else:c.line('Foundation '+name,*trans(*p[:2]),*trans(*p[2:]),INK,max(1.18,width*f*1.85))
        c.start('Tower coupling on the '+key)
        for name,p,width,t in d['rigid' if key=='jacket' else 'fixed']:
            c.line(name,*trans(*p[:2]),*trans(*p[2:]),SLATE,2.35 if key=='jacket' else 1.7,'dash')
        c.dot('Rigid interface',*trans(*p[2:]),5.5 if key=='jacket'else 3.2,INK)
    c.start(dict(jacket='Three-leg jacket from the reference geometry',other='Four-leg reference and cut ends',joint='J6 with four braces and two legs')[key])
    for tag,p,thick,tone in d[key]:
        idx=int(tag.split(' ')[0][1:])
        dark=('193D55','508198','ABD4DF')
        pale=('7095A7','ADCBD7','DBEFF1')
        cols=pale if tone in ('78929F','8A99A3')else dark
        if key=='joint':
            cols=('8A2747','BB4863','F39AA7') if idx==26 else (dark if idx in (3,6) else ('0F5576','2693B5','91D6E1'))
        elif key=='jacket' and idx==58:
            assert tag.startswith('M58 J29 to J14 ')
            marker=trans(*p[2:])
            cols=('003F65','006FA8','00ABDA')
        wd=max(1.75,thick*f)
        segment(c,tag,*[trans(*point)for point in (p[:2],p[2:])],wd,cols,key!='other')
    if key=='jacket':c.site('J14 end of M58',58,*marker,7,B,WHT,1.55)
    if key=='joint':c.dot('J6 centre',x,y,5.1,'B83258',WHT,1.9)
    c.close()
