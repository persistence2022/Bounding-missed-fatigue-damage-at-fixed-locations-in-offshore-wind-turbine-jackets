from pathlib import Path
import argparse, csv, math, json
import numpy as np
from math import cos,sin,pi,radians,sqrt
HERE=Path(__file__).resolve().parent
BASE=HERE.parent/'Supplement'
SOURCE_GEOMETRY=BASE/'figures/geometry'
OUT=HERE/'geometry'
DATA=BASE/'inputs'
OUT.mkdir(exist_ok=True,parents=True)
BLUE='006FA8';NAVY='103B55';INK='153142';MUTE='456170';WARM='BA4900'
GOLD='CA7A07';TEAL='007C69';RED='AB415D';PURPLE='78508E'
EDGE='8FA9B6';FAINT='CEDFE5';PALE='EAF3F6';WATER='EEF7FA';WHITE='FFFFFF'
W=190*72/25.4
SOURCE='Mroczek et al. (2023). Wind Energy Science 8, 807. https://doi.org/10.5194/wes-8-807-2023'
def xy(values):
    return np.asarray(values,float).round(6).tolist()
def mix(a,b,v):
    A=np.array([int(a[i:i+2],16)for i in (0,2,4)])
    B=np.array([int(b[i:i+2],16)for i in (0,2,4)])
    return ''.join('%02X'%int(round(q)) for q in ((1-v)*A+v*B))
class Diagram:
    def __init__(self,tag,height,sources):
        self.tag=tag
        self.width=W
        self.height=height
        self.groups=[]
        self.sources=sources
        self.n=0
        self.group('Artboard')
        self.rect(0,0,W,height,WHITE)
    def group(self,title):
        assert title not in [r['name'] for r in self.groups]
        self.groups.append(dict(name=title,items=[]))
    def put(self,k,b,c=INK,lw=.6,dash=1,arr=0,fill='',name=None,**kw):
        self.n+=1
        assert np.isfinite(b).all() and arr in (-1,0,1,2,3)
        d=dict(name=f'{name or k} {self.n}',kind=k,box=xy(b),color=c,lw=round(lw,5),dash=dash,arr=arr,fill=fill,**kw)
        self.groups[-1]['items'].append(d)
    def line(self,a,b,c=INK,lw=.65,dash=1,name='Line'):
        self.put('line',list(a)+list(b),c,lw,dash,name=name)
    def arrow(self,a,b,c=INK,lw=1.1,arr=2,dash=1,name='Flow'):
        self.put('flow',list(a)+list(b),c,lw,dash,arr,name=name)
    def rect(self,x,y,w,h,fill='',c='',lw=.5):
        self.put('rect',[x,y,w,h],c,lw,fill=fill)
    def dot(self,x,y,r,fill,c='',lw=.5,name='Marker'):
        self.put('oval',[x-r,y-r,2*r,2*r],c,lw,fill=fill,name=name)
    def polygon(self,p,fill='',c='',lw=.5,name='Surface'):
        self.put('path',list(p)+[p[0]],c,lw,fill=fill,name=name)
    def path(self,p,c=INK,lw=.6,dash=1,arr=0,name='Polyline'):
        self.put('path',p,c,lw,dash,arr,name=name)
    def text(self,x,y,t,size=8.5,c=INK,align='c',bold=False,w=None,name='Label'):

        a='lcr'.index(align)
        if w is None:w=max(1.75*size,0.83*size*len(t))
        if a==0:w=min(w,W-x)
        elif a==2:w=min(w,x)
        else:w=min(w,2*min(x,W-x))
        h=size*1.32
        assert x-w*a/2>-.02 and t and not t.endswith('.')
        self.put('text',[x-w*a/2,y-h/2,w,h],c,size=size,align=a+1,bold=bold,label=t,name=name)
    def panel(self,x,y,ch):
        self.text(x,y,f'({ch})',10,NAVY,'l',True,16,'Panel number')
    def header(self,y,ch,t):
        self.group('Section '+ch)
        self.panel(5,y,ch)
        self.text(22,y,t,10,NAVY,'l',True,420,'Panel heading')
    def export(self):
        OUT.mkdir(exist_ok=True,parents=True)
        p=OUT/(self.tag+'.json')
        p.write_text(json.dumps(vars(self),ensure_ascii=False,separators=(',',':'))+'\n',encoding='utf-8')
        print(p.name,'%.2f x %.2f mm'%(W*25.4/72,self.height*25.4/72),self.n,'native objects',len(self.groups),'modules')
def data3():
    root=DATA/'structure'
    def get(key):return np.loadtxt(root/(key+'.csv'),skiprows=1,delimiter=',')
    n=get('nodes');m=get('members');p=get('properties')
    assert n.shape==(30,4) and m.shape==(63,4)
    N={int(v[0]):v[1:4] for v in n}
    M={int(e):(int(a),int(b),p[int(i)-1,4],p[int(i)-1,5]) for e,a,b,i in m}
    assert M[26]==(21,6,1.1,.07) and M[3]==(3,6,1.2,.052)
    assert sorted(e for e,v in M.items() if 6 in v[:2])==[3,6,23,26,33,36]
    return N,M


def axes(az,el):
    a,b=radians(az),radians(el)

    mat=np.array([[-sin(a),cos(a),0],[cos(a)*sin(b),sin(a)*sin(b),-cos(b)],[cos(b)*cos(a),cos(b)*sin(a),sin(b)]])
    assert np.allclose(mat@mat.T,np.eye(3),atol=1e-13)
    return mat
def project(n,az,el,center,x,y,s):
    mat=axes(az,el)
    def view(v):return s*(mat@(np.array(v)-center))+np.array([x,y,0.])
    return {j:view(v) for j,v in n.items()},view
def gridmeet(a,b,c,d):
    mat=np.column_stack([(b-a)[:2],(c-d)[:2]])
    det=mat[0,0]*mat[1,1]-mat[0,1]*mat[1,0]
    if abs(det)<1e-8:return None
    t,u=np.linalg.solve(mat,(c-a)[:2])
    if min(t,u)<1e-6 or max(t,u)>1-1e-6:return None
    behind=(a[2]+t*(b[2]-a[2])<c[2]+u*(d[2]-c[2]))
    if not behind:return None
    return t,np.linalg.norm(mat[:,1])/abs(det)
def rods(d,P,M,s,selected=None,lead=None,tone=True,inflate=1,minimum=.45):

    selected=selected or {};lead=lead or {}
    sequence=sorted(M,key=lambda i:(i in selected,(P[M[i][0]][2]+P[M[i][1]][2])))
    for i in sequence:
        v,w,diam,_=M[i];a=P[v];b=P[w];width=max(minimum,diam*s*inflate)
        c=selected.get(i,lead.get(i,NAVY if (a[2]+b[2])>=0 else '78929F'))
        if i not in selected and i not in lead:
            c=mix(c,WHITE,.12 if width<2 else 0)
        gaps=[]
        for j,(k,l,od,_) in M.items():
            if v in (k,l) or w in (k,l):continue
            z=gridmeet(a,b,P[k],P[l])
            if z:
                pos,fac=z;cut=fac*(max(minimum,od*s*inflate)*.42)
                gaps.append((pos-cut,pos+cut))
        last=0
        for u,t in sorted(gaps)+[(1,1)]:
            if u>last+1e-5:
                p=(a+last*(b-a))[:2];q=(a+u*(b-a))[:2]
                if np.linalg.norm(q-p)>.01:
                    lab=f'M{i} J{v} to J{w}'
                    d.line(p,q,c,width,name=lab)
                    if tone and width>=1.5:
                        d.line(p,q,mix(c,WHITE,.27),width*.58,name=lab+' inner stroke')
            last=max(last,t)
def unit(v):
    return v/np.linalg.norm(v)


def ticks(d,x,y,w=15):
    d.line((x-w/2,y),(x+w/2,y),NAVY,.85)
    for a in np.linspace(-w/2+3,w/2,4):
        d.line((x+a,y),(x+a-2.8,y+3),MUTE,.55)
def cable(d,a,b,tag='Rigid coupling'):
    d.line(a[:2],b[:2],MUTE,.72,4,tag)
def coord(d,pt,start,end,label,align='l',c=INK,dy=0,bold=False):
    d.path([pt[:2],start,end],c,.55)
    d.text(end[0]+(2.6 if align=='l' else -2.6),end[1]+dy,label,8.5,c,align,bold)


def spring(d,x,y):
    d.path([[x,y],[x,y+2],[x-2.8,y+3.2],[x+2.8,y+5.3],[x-2.8,y+7.3],[x+2.8,y+9.4],[x,y+10.8],[x,y+12.8]],NAVY,.77,name='Soil flexibility')
    ticks(d,x,y+12.8,12.2)
def mark(d,point,r=1.9,c=NAVY):
    d.dot(*point[:2],r,c,WHITE,.47,'Joint')


def cut_model():
    N,M=data3()
    U=lambda j:unit(N[j]-N[6])
    h=U(3);v=unit(np.cross(h,U(21)+U(20)));P=np.eye(3)-2*np.outer(v,v)
    axes={0:h};radius={0:.574,26:.515,23:.515,36:.49,33:.49}
    for a,b in [(26,23),(36,33)]:
        w=unit(U(M[a][0])+P@U(M[b][0]));axes[a]=w;axes[b]=P@w
    z=axes[26];c=unit(h-z*(h@z));q=np.cross(-z,c)
    def sweep(k,phi):

        rot=np.outer(np.cos(phi),c)+np.outer(np.sin(phi),q)
        e=radius[26]*rot
        u=axes[k];perp=z-(z@u)*u;off=e-np.outer(e@u,u)
        v=off@perp;w=perp@perp;det=v*v-w*(np.sum(off**2,axis=1)-radius[k]**2)
        a=(np.sqrt(np.maximum(det,0))-v)/w
        allow=(det>=0)&(a>0)
        if k:allow &= (e+np.outer(a,z))@u>=0
        return np.where(allow,a,-np.inf)
    phi=np.linspace(0,2*pi,1025)
    cord=radius[26]*(np.outer(np.cos(phi),c)+np.outer(np.sin(phi),q))
    g=DATA/'shell/refinement'
    tab=list(csv.DictReader((g/'points.csv').open(encoding='utf-8-sig')))
    curves=[]
    for code,prior in [('A',[0]),('B',[0,23]),('C',[0,36,33,23])]:
        def contact(p):
            vals=np.stack([sweep(j,p) for j in prior])
            return np.max(vals,0),np.array(prior)[vals.argmax(0)]
        s,who=contact(phi);xyz=np.outer(s,z)+cord;assert np.isfinite(s).all()
        err=[]
        for row in tab:
            if row['tag']==code.lower()+'uh2':
                i=int(row['point'])-1
                assert who[i]==int(row['parent'])
                err.append(max(abs(xyz[i]-[float(row[t])for t in 'xyz'])))
        assert max(err)<1e-10
        pieces=[];segs=np.nonzero(np.diff(who))[0]
        x0=0
        for j in list(segs)+[1024]:
            lo=phi[j]
            if j<1024:
                hi=phi[j+1]
                for _ in range(38):
                    mid=(lo+hi)/2
                    if contact([mid])[1][0]==who[j]:lo=mid
                    else:hi=mid
            pts=np.unique(np.r_[x0,phi[(phi>x0)&(phi<lo)],lo])
            pieces.append([int(who[j]),np.degrees(pts),contact(pts)[0]])
            x0=lo
        curves.append((code,s,who,pieces))
        print(code,'tested paths',len(err),'coordinate error',max(err),'m')
    return h@z,curves,[r for r in tab if r['tag']=='auh2' and r['point']=='1']
def figS1():
    co,sets,readout=cut_model()
    si=sqrt(1-co*co)
    d=Diagram('Figure_S1',344,[SOURCE])
    d.group('Two surfaces in the axial section')
    d.panel(5,9,'a')
    def proj(a,b):return np.array([84+a*44,180-b*44])
    def along(s,side):return proj(s*si-side*.515*co,s*co+side*.515*si)
    def col(x):return TEAL if x==0 else (BLUE if x==23 else PURPLE)
    A=sets[0][1]
    assert abs(A[0]*si-.515*co-.574)<1e-12
    d.rect(84-.574*44,10,.574*88,185,PALE)
    for i in (-.574,.574):
        d.line(proj(i,-.34),proj(i,3.86),TEAL,1.3)
    d.line(proj(0,-.34),proj(0,3.86),MUTE,.5,4)
    d.line(proj(-.8,0),proj(.16,0),MUTE,.5,4)
    d.polygon([along(A[0],1),along(3.78,1),along(3.78,-1),along(A[512],-1)],'FBEDF1',RED,1)
    d.line(proj(0,0),along(3.78,0),MUTE,.55,4)
    mark(d,proj(0,0),1.8,INK);mark(d,along(A[0],1),2.6,RED)
    d.text(44,43,'Chord',8.5,TEAL,bold=True,w=30)
    coord(d,along(3.32,-1),(205,47),(218,47),'M26',c=RED,bold=True)
    coord(d,along(A[0],1),(91,60),(77,60),'0°','r',c=RED)
    coord(d,along(A[512],-1),(144,175),(180,175),'180°',c=RED)
    coord(d,proj(0,0),(67,158),(38,158),'J6','r',bold=True)
    d.path([proj(1.50*sin(t),1.50*cos(t))for t in np.linspace(0,math.acos(co),25)],NAVY,.7)
    d.text(96.5,105,f'{math.degrees(math.acos(co)):.2f}°',8,NAVY,w=28)
    d.line((174,144),(218,144),INK,.95)
    for x in (174,218):d.line((x,142),(x,146),INK,.8)
    d.text(196,153,'1 m',8,INK,w=28)
    d.group('Readout locations on the two members')
    d.panel(268,9,'b')
    x,y,scale=374,177,1000
    d.text(x,10,'Chord',8.5,TEAL,bold=True,w=40)
    d.text(x+75,20,'M26',8.5,RED,bold=True,w=40)
    for i in readout:
        base=i['face']=='brace';t=np.array([si,-co])if base else np.array([0.,-1.])
        O=np.array([x,y]);c=RED if base else TEAL
        d.line(O,O+t*152,c,1.6)
        for j,key in enumerate(['first_m','second_m']):
            val=float(i[key])*1000;q=O+val*t
            d.dot(*q,2.7,c,WHITE,.6)
            if base:
                coord(d,q,(457,q[1]),(463,q[1]),f'{val:.2f} mm',c=c)
            else:
                coord(d,q,(359,q[1]),(350,q[1]),f'{val:.2f} mm','r',c=c)
    d.dot(x,y,2.75,INK,WHITE,.55)
    d.text(x,190,'0° intersection',8.5,NAVY,bold=True,w=112)
    d.line((457,161),(507,161),INK,.95)
    for xj in (457,507):d.line((xj,159),(xj,163),INK,.8)
    d.text(482,171,'50 mm',8,INK,w=45)

    rows=[]
    for i,(name,s,who,parts) in enumerate(sets):
        d.group('Developed M26 trim in order '+name)
        left=3+179*i;u=left+26;v=314
        d.panel(left+2,213,'cde'[i])
        d.text(left+27,213,'Order '+name,8.5,NAVY,'l',True,43)
        legend=sorted(set(who))
        for j,k in enumerate(legend):
            x=left+64+j*37.8
            style={0:1,23:4,36:3}[k]
            d.line((x,213),(x+9.5,213),col(k),1.2,style)
            d.text(x+12.5,213,'Leg' if k==0 else 'M'+str(k),8,col(k),'l',w=19)
        def view(a,b):return [u+140*a/360,v-34*b]
        d.text(u+4,224,'Axial distance (m)',8,MUTE,'l',w=107)
        for k in range(3):
            pt=view(0,k)
            if k:d.line(pt,view(360,k),FAINT,.4)
            d.text(u-7,pt[1],str(k),8,INK,'r',w=12)
        for k in range(0,361,90):
            pt=view(k,0)
            d.line(pt,[pt[0],v+2.4],MUTE,.55)
            d.text(pt[0],v+9,str(k)+'°',8,INK,w=25)
        d.line(view(0,2.55),view(0,0),MUTE,.6);d.line(view(0,0),view(360,0),MUTE,.6)
        for k,ang,s0 in parts:
            d.path([view(t,y0)for t,y0 in zip(ang,s0)],col(k),1.2,{0:1,23:4,36:3}[k],name=f'Order {name} trim on parent {k}')
        d.text(u+70,336,'M26 azimuth',8.5,INK,w=115)
        rows.extend([name,i+1,i*360/1024,v,int(w)] for i,(v,w)in enumerate(zip(s[:-1],who[:-1])))
    d.export()
    with (OUT/'developed_edges.csv').open('w',encoding='utf-8',newline='') as f:
        wr=csv.writer(f);wr.writerow(['order','station','theta_deg','axial_distance_m','parent']);wr.writerows(rows)


def response():
    a,check,bands=[np.loadtxt(SOURCE_GEOMETRY/(f'response_{name}.csv'),delimiter=',',skiprows=1)
                   for name in ['window','check','bands']]
    assert a.shape==(401,11) and abs(a[0,0]-100)<1e-9 and abs(a[-1,0]-104)<1e-9
    assert np.allclose(check[:,0],[2914,3319]) and max(check[:,-1])<1e-10
    for j in range(2):
        u,y,p,b,z=a[:,1+5*j:6+5*j].T
        assert max(abs(y-p-b))<1.e-11 and max(abs((p-b)*check[j,5]-z))<1.e-11
        for k in (0,1):
            q=bands[(bands[:,0]==check[j,0])&(bands[:,1]==3*k)]
            assert len(q)==5 and abs(sum(q[:,6])/check[j,6+k]-1)<1.e-10
    return a,check,bands

def symbol(d,x,y,k,color,size=2.3,fill=None):
    a=size;f=fill or color
    if k==0:d.dot(x,y,a,f,color,.78)
    elif k==1:d.polygon([[x,y-a*1.2],[x+a*1.2,y],[x,y+a*1.2],[x-a*1.2,y]],f,color,.78)
    elif k==2:d.rect(x-a*.91,y-a*.91,a*1.82,a*1.82,f,color,.78)
    else:raise ValueError(k)

def figS20():
    a,check,bands=response()
    d=Diagram('Figure_S20',357,[SOURCE])
    d.group('Orthogonal splitting of the full response')
    d.panel(4,8,'a')
    x=20;y=55;l=173;v=l*sqrt(check[0,9]/check[0,8])
    d.line([8,y],[207,y],EDGE,.6,4)
    d.arrow([x,y],[x+l,y-v],BLUE,1.35)
    d.arrow([x,y],[x+l,y+v],RED,1.22,2,4)
    d.arrow([x,y],[x+l,y],TEAL,1.0)
    d.arrow([x+l,y],[x+l,y-v],NAVY,1.12)
    d.arrow([x+l,y],[x+l,y+v],MUTE,1.12,2,4)
    d.path([[x+l-6,y],[x+l-6,y-6],[x+l,y-6]],NAVY,.65)
    d.dot(x,y,1.68,NAVY)
    d.text(125,28,'D',9.1,BLUE,bold=True,w=25)
    d.text(119,83,'Reflected field',8.7,RED,bold=True,w=79)
    d.text(213,35,'Residual B',8.45,NAVY,'l',w=53)
    d.text(213,54,'Projection K',8.45,TEAL,'l',w=53)
    d.text(213,74,'Reversed B',8.45,MUTE,'l',w=53)
    d.text(135,97,'Squared norm shares',8.4,MUTE,w=137)
    d.text(61,97,f'K   {check[0,8]*100:.2f}%',8.4,TEAL,'r',True,54)
    d.text(206,97,f'B   {check[0,9]*100:.2f}%',8.4,NAVY,'l',True,54)
    d.group('Local matching over the full time window')
    d.panel(276,8,'b')
    for i,(lab,col)in enumerate([('Reflected',RED),('D',BLUE)]):
        xx=358+94*i;symbol(d,xx,10,1-i,col,2.25,WHITE if i==0 else BLUE)
        d.text(xx+8,10,lab,8.4,INK,'l',w=49)
    X=lambda z:322+(z-26)*200/28
    for j in range(30,51,5):
        d.line([X(j),24],[X(j),78],FAINT,.5)
        d.text(X(j),85,str(j),8.1,INK,w=22)
    d.line([322,78],[522,78],MUTE,.6)
    d.text(419,98,'Local RMS stress (MPa)',8.5,INK,w=140)
    for j,r in enumerate(check):
        y=37+28*j;xx,xt=X(r[3]/r[5]),X(r[3])
        d.text(315,y,['M58','M31'][j],8.45,NAVY,'r',True,29)
        d.arrow([xx,y],[xt+np.sign(xx-xt)*3.5,y],MUTE,.94)
        symbol(d,xx,y,1,RED,2.36,WHITE);symbol(d,xt,y,0,BLUE,2.42)
        d.rect([418,425][j]-27,y-4.95,54,10,WHITE)
        d.text([418,425][j],y,f'Gain   {r[5]:.4f}',8.45,MUTE,w=63)
    for j,tag in enumerate(['J14–M58','J22–M31']):
        xx=269*j
        d.group('Local histories at '+tag)
        d.panel(4+xx,118,'cd'[j])
        d.text(xx+25,118,f'{tag}   {check[j,2]:g}°',8.6,NAVY,'l',True,85)
        x0=xx+34;w=221
        d.text(xx+12,133,'Stress (MPa)',8.1,MUTE,'l',w=65)
        X=lambda tm:x0+w*(tm-100)/4
        Y=lambda z:174-z*.397
        for z in (-100,-50,0,50):
            d.line([x0,Y(z)],[x0+w,Y(z)],EDGE if z==0 else FAINT,.5)
            d.text(x0-6,Y(z),str(z).replace('-','−'),8.1,INK,'r',w=24)
        d.path([[x0,Y(81)],[x0,Y(-106)],[x0+w,Y(-106)]],MUTE,.64)
        for tm in range(100,105):d.text(X(tm),224,str(tm),8.15,INK,w=22)
        d.text(x0+w/2,235,'Time (s)',8.5,INK,w=96)
        for k,(col,ln,nm) in enumerate([(BLUE,1,'D'),(RED,4,'Matched reversal')]):
            xp=xx+133+k*39
            d.line((xp,118),(xp+15,118),col,1.13,ln)
            d.text(xp+18,118,nm,8.3,INK,'l',w=71)
            d.path([[X(t),Y(z)] for t,z in a[:,[0,5*j+(2 if k==0 else 5)]]],
                   col,1.04,ln,name=tag+' '+nm+' at 0.01 s')
        d.group('Full record damage by stress range at '+tag)
        d.panel(4+xx,253,'ef'[j])
        d.text(xx+25,253,'CP damage (ppm)',8.6,INK,'l',w=92)
        for m in range(0,151,50):
            y=328-m*.406
            d.line([x0,y],[x0+w,y],MUTE if m==0 else FAINT,.5)
            d.text(x0-6,y,str(m),8.1,INK,'r',w=23)
        d.line([x0,265],[x0,328],MUTE,.63)
        pts=x0+w*(np.arange(5)+.5)/5
        for i,t in enumerate(['0','CP knee','120','180','240']):
            d.text(pts[i],336.3,t,8.1,INK,w=43)
        d.text(x0+w/2,348,'Lower edge of stress range band (MPa)',8.5,INK,w=205)
        for k,col in enumerate([BLUE,RED]):
            q=bands[(bands[:,0]==check[j,0])&(bands[:,1]==3*k)]
            cp=1e6*q[:,6]
            xp=xx+112+k*73
            d.rect(xp,249.9,7,6.2,col)
            d.text(xp+10,253,('Rev  ' if k else 'D  ')+f'{sum(cp):.4f}',8.3,col,'l',True,62)
            for i,n in enumerate(cp):
                x=pts[i]+(k-.5)*12.0
                d.rect(x-5.5,328-n*.406,11,n*.406,col)
    d.export()

def figS30():

    case=BASE/'results/readings/frontier'
    arr=lambda name:np.loadtxt(case/(name+'.csv'),delimiter=',',skiprows=1)
    coords=arr('sites');cover=arr('cover');adv=arr('adverse')
    coord5=coords[coords[:,0]==5]
    tab=list(csv.DictReader((DATA/'table_A1.csv').open(encoding='utf-8-sig')))
    N,M=data3();sec=[18,46,52];tint=[NAVY,BLUE,TEAL];order=[0,1,2,2,2]
    intervals=[]
    for i,g in enumerate(order):
        t=cover[cover[:,3+i]>=.999]
        assert np.all(t[:,0]==sec[g]) and np.allclose(np.diff(t[:,1]),t[:-1,2])
        start=t[0,1];end=t[-1,1]+t[-1,2]
        if i>=3:assert start>intervals[-1][3]
        key=coord5[(coord5[:,1]==sec[g])&(coord5[:,3]>=start)&(coord5[:,3]<=end)]
        assert len(key)==1
        intervals.append([i+1,sec[g],start,end,key[0,3],int(adv[i,1]),int(adv[i,2])])
    with (OUT/'admissible_arcs.csv').open('w',encoding='utf-8',newline='')as file:
        w=csv.writer(file)
        w.writerow(['case','section','outer_left_deg','outer_right_deg','five_point_angle_deg','map','law'])
        w.writerows(intervals)
    d=Diagram('Figure_S30',312,[SOURCE])
    d.group('Three members in the 15 MW frame')
    d.panel(4,8,'a')
    scale=2.75
    p,v=project(N,-82,11,[0,0,0],92,104,scale)
    d.rect(5,104,167,60*scale*cos(radians(11)),WATER)
    d.line([5,104],[172,104],BLUE,.58)
    d.text(6,97,'0 m',8.2,MUTE,'l',w=33)
    d.text(6,259,'−60 m',8.2,MUTE,'l',w=38)
    d.text(91,9,'15 MW',9,NAVY,bold=True,w=70)
    for j in (16,17,18):spring(d,*p[j][:2])
    t=v([0,0,30])
    for j in (1,2,3):cable(d,p[j],t)
    mark(d,t,2)

    rods(d,p,M,scale,{36:NAVY,31:TEAL,58:BLUE},{q:'91ABB7' for q in M},tone=False)
    d.group('Ends of selected braces')
    for j,(section,k,x,y,r)in enumerate([(18,6,33,128,'r'),(46,14,149,225,'l'),(52,22,144,129,'l')]):
        color=tint[j];no=int(tab[section-1]['member'])
        assert k==int(tab[section-1]['joint']) and k in M[no][:2]
        mark(d,p[k],3.13,color)
        x1=x+(5 if r=='r'else -5)
        d.path([p[k][:2],(x1,y),(x,y)],color,.71)
        tx=x+(-2 if r=='r' else 2)
        d.text(tx,y-4,'J'+str(k),8.5,color,r,True,27)
        d.text(tx,y+6,'M'+str(no),8.5,color,r,True,27)
    d.line((20,302),(20+10*scale,302),NAVY,.92)
    for k in (20,20+10*scale):d.line((k,300),(k,304),NAVY,.68)
    d.text(55,302,'10 m',8.4,MUTE,'l',w=41)
    for j,idx in enumerate(sec):
        t=tab[idx-1];label='J'+t['joint']+'–M'+t['member']
        d.group(label+' local section')
        x=239+119*j;y=62;r=36
        c=tint[j];cx,cy=x,y
        def pt(az,f=1):return [cx+r*f*cos(radians(az)),cy-r*f*sin(radians(az))]
        assert float(t['d_m'])==1 and float(t['t_m'])==.02
        d.panel(x-55,8,'bcd'[j])
        d.text(x,9,label,8.8,c,bold=True,w=70)
        d.dot(x,y,r,FAINT,c,.76);d.dot(x,y,r*.96,WHITE,EDGE,.45)
        for b0 in range(0,360,15):
            d.line(pt(b0),pt(b0,.86 if b0%90==0 else .93),MUTE,.52)
        d.line(pt(180,.86),pt(0,.86),EDGE,.5,4)
        d.line(pt(90,.86),pt(270,.86),EDGE,.5,4)
        d.path([pt(t,.61) for t in np.linspace(12,83,35)],MUTE,.72,arr=2)
        d.text(x,y-43,'90°',8.0,MUTE,w=24)
        d.text(x+45,y-7,'0°',8.1,NAVY,w=16)
        d.text(x-46,y-7,'180°',8.1,NAVY,w=21)
        d.text(x,y+46,'Zero toward J'+t['toward'],8.35,MUTE,w=94)
        for case in intervals:
            i,g,a,b,v0,_,_=case
            if g!=idx:continue
            d.line([x,y],pt(v0),c,.9)
            d.path([pt(q,1.12) for q in np.linspace(a,b,30)],c,1.92,4 if i==4 else 1)
            symbol(d,*pt(v0),j,c,1.78,WHITE)
        d.dot(x,y,2.65,WHITE,NAVY,.57);d.dot(x,y,1,NAVY)
    d.group('Placement and outer interval legend')
    d.line((194,127),(211,127),MUTE,1.83)
    d.text(215,127,'Outer arc at 99.9%',8.45,INK,'l',w=78)
    for k,n in enumerate(['M36','M58','M31']):
        x=302+42*k;symbol(d,x,127,k,tint[k],2.05,WHITE)
        d.text(x+6,127,n,8.2,INK,'l',w=28)
    d.text(481,127,'Five fixed angles',8.45,INK,w=95)
    for j,(x0,x1)in enumerate([(352,360),(178,190),(296,340)]):
        d.group('Unwrapped angular intervals for '+str(sec[j]))
        y0=153+j*57;d.panel(184,y0-7,'efg'[j])
        c=tint[j];X=lambda z:217+216*(z-x0)/(x1-x0)
        d.line([217,y0],[433,y0],FAINT,.65)
        for angle in np.linspace(x0,x1,5):
            x=X(angle)
            d.line([x,y0+7],[x,y0+10],MUTE,.52)
            d.text(x,y0+17,f'{angle:g}°',8.15,INK,w=26)
        kk=0
        for i,g,a,b,r0,_,_ in intervals:
            if g!=sec[j]:continue
            d.line([X(a),y0],[X(b),y0],c,2.05,4 if i==4 else 1)
            d.text(X((a+b)/2),y0-9.0,'Case '+str(i),8.15,c,bold=True,w=42)
            symbol(d,X(r0),y0,j,c,2.89,WHITE)
            t=(-12+12*kk) if j==2 else 0
            symbol(d,455,y0+t,j,c,1.8,WHITE)
            d.text(462,y0+t,f'{r0}°',8.4,c,'l',True,72)
            kk+=1
    d.text(325,302,'Local angle',8.5,INK,w=115)
    d.export()

if __name__=='__main__':
    ap=argparse.ArgumentParser()
    ap.add_argument('figures',nargs='*',help='Select S1 S20 S30')
    ids=ap.parse_args().figures
    functions={k[3:]:f for k,f in globals().items() if k.startswith('fig') and callable(f)}
    for tag in (ids or functions):
        functions[tag]()
